#!/usr/bin/env python3
import datetime
import importlib
import json
import logging
import os
import shutil
import signal
import sys
import time

from pathlib import Path
from threading import Event

import urllib3

import bcl2fastq_pipeline.afterFastq
import bcl2fastq_pipeline.findFlowCells
import bcl2fastq_pipeline.makeFastq
import bcl2fastq_pipeline.misc

from bcl2fastq_pipeline import (
    analysis_qc,
    analysis_resume,
    analysis_snapshots,
    initial_holds,
    notification_delivery,
    notifications,
    preflight,
    processing_times,
    project_corrections,
    project_holds,
    project_lifecycle,
    project_scheduling,
    sequencing_delivery,
    undetermined_fastqs,
    workflow_config,
)
from bcl2fastq_pipeline.config import PipelineConfig
from bcl2fastq_pipeline.state import (
    ExecutionLeaseError,
    FlowcellStateStore,
    StateConflictError,
    output_entries,
    resolve_output_path,
)

urllib3.disable_warnings(urllib3.exceptions.InsecureRequestWarning)
gotHUP = Event()


def breakSleep(signo, _frame):
    gotHUP.set()


def sleep(cfg):
    gotHUP.wait(timeout=float(cfg.static.system["sleeptime"]) * 60 * 60)
    gotHUP.clear()


def setup_logging(verbosity: int = 1) -> None:
    level = logging.DEBUG if verbosity > 1 else logging.INFO
    fmt = "%(asctime)s [%(levelname)s] %(name)s: %(message)s"
    logging.basicConfig(level=level, format=fmt, datefmt="%Y-%m-%d %H:%M:%S")


def report_run_error(cfg, log, message, store=None, stage=None):
    """Log, persist, and state-track a run failure before clearing its context."""
    error_info = sys.exc_info()
    log.exception(message)
    report_path = None
    try:
        report_path = bcl2fastq_pipeline.misc.write_error_report(error_info, message)
    except Exception:
        log.exception("Unable to write the flowcell error report")

    signature = bcl2fastq_pipeline.misc.error_failure_signature(stage, error_info, message)
    recorded = False
    if store is not None and stage is not None and cfg.run.run_id:
        try:
            store.fail_stage(
                cfg.run.run_id,
                stage,
                summary=message,
                report_path=report_path,
                failure_signature=signature,
            )
            recorded = True
        except Exception:
            log.exception("Unable to record the flowcell failure in state")
    try:
        if report_path is not None and recorded:
            bcl2fastq_pipeline.misc.send_error_report(
                cfg, report_path, stage, error_info, store, signature
            )
    except Exception:
        log.exception("Unable to deliver the flowcell error email; original failure retained")
    finally:
        cfg.run.reset()
    return report_path


def _run_reporting(cfg, start_time):
    # Email-only metrics and composition happen after this stage is committed.
    return bcl2fastq_pipeline.afterFastq.reporting_steps()


def _prepare_workflow(cfg, store, state):
    """Use completed analysis metadata for downstream-only retries."""
    stage = state["current_stage"]
    metadata = state["stages"]["analysis"]["metadata"]
    workflow = metadata.get("workflow")
    project_workflows = metadata.get("project_workflows")
    cfg.run.project_workdirs = (
        {
            project: Path(identity["path"])
            for project, identity in metadata.get("workdirs", {}).items()
        }
        if stage in ("reporting", "finalization")
        else {}
    )
    if stage in ("reporting", "finalization") and project_workflows:
        workflow_config.prepare_execution(
            cfg, stage, workflow=workflow, project_workflows=project_workflows
        )
        return
    if stage in ("reporting", "finalization") and workflow is None:
        projects = state["projects"] or bcl2fastq_pipeline.afterFastq.get_project_names(
            bcl2fastq_pipeline.afterFastq.get_project_dirs(cfg)
        )
        workflow = workflow_config.workflow_from_projects(cfg, projects)

        def record_workflow(current):
            current["stages"]["analysis"]["metadata"]["workflow"] = workflow
            return current

        store.mutate(cfg.run.run_id, record_workflow)
    workflow_config.prepare_execution(cfg, stage, workflow=workflow)


def _run_state_backed_flowcell(cfg, store, log, *, prepare=False):
    run_id = cfg.run.run_id
    with store.execution_lease(run_id):
        project_corrections.recover(store, run_id)
        analysis_snapshots.recover(store, run_id)
        if prepare:
            current = store.read(run_id)
            if current["status"] != "queued":
                raise StateConflictError(f"Run {run_id} is no longer queued; inspect its state")
            output = resolve_output_path(current["output_path"], run_id, cfg)
            output_entries(output, allow_missing=current["current_stage"] == "demultiplexing")
            if current["output_path"] != str(output):
                store.write({**current, "output_path": str(output)})
            if not project_corrections.current(current) and not current.get("project_continuation"):
                bcl2fastq_pipeline.findFlowCells.newFlowCell()
                if not cfg.run.run_id:
                    return
        state = store.begin_attempt(run_id, cfg=cfg)
        if project_corrections.current(state):
            project_corrections.prepare_execution(store, run_id, cfg)
        continuation = state.get("project_continuation", False)
        if continuation:
            project_holds.restore_execution(cfg, state)
        else:
            project_scheduling.restore(cfg, store, state)
        cfg.run.project_lifecycle = project_lifecycle.ProjectLifecycle(cfg, store)
        requested_projects = (state.get("restart_request") or {}).get("projects")
        if requested_projects is not None:
            cfg.run.selected_projects = set(requested_projects)
        start_time = datetime.datetime.now()
        processing_started = time.monotonic()

        if not bcl2fastq_pipeline.misc.enoughFreeSpace():
            raise RuntimeError("Insufficient free space!")

        for initial, stage in _processing_stages(store, run_id):
            current = store.read(run_id)
            if current["stages"][stage]["status"] == "queued":
                store.start_stage(run_id, stage)

            try:
                request = current.get("restart_request") or {}
                resume = request.get("analysis_resume")
                if "analysis_resume" in request and (not isinstance(resume, dict) or not resume):
                    raise StateConflictError("Malformed resume request. Preview and queue again.")
                if stage in {"demultiplexing", "analysis"}:
                    result = preflight.run_preflight(cfg, store, stage)
                    if initial and not resume and not continuation:
                        preflight.freeze_execution_inputs(cfg, store)
                    project_scheduling.freeze(cfg, store, result)
                    initial_holds.initialize(store, run_id, result)
                    if resume and stage == "analysis":
                        context = analysis_resume.inspect(
                            current,
                            selection=cfg.run.input_selection
                            or preflight.InputSelection(
                                cfg.output_path / "SampleSheet.csv",
                                cfg.output_path / "Sample-Submission-Form.xlsx",
                            ),
                            result=result,
                        )
                        analysis_resume.verify(resume, context)

                        def record_execution(current_state):
                            current_state["attempts"][-1]["analysis_resume"]["execution"] = {
                                "snakemake_executable": shutil.which("snakemake"),
                                "command": bcl2fastq_pipeline.afterFastq.snakemake_command(
                                    resume=True
                                ),
                                "bfq_python": sys.executable,
                            }
                            return current_state

                        store.mutate(run_id, record_execution)
                        resume_options = {"workflow": resume["workflow"]}
                        if resume.get("project_workflows"):
                            resume_options["project_workflows"] = resume["project_workflows"]
                        workflow_config.prepare_execution(cfg, "reporting", **resume_options)
                    if prepare and not cfg.run.custom:
                        raise RuntimeError("BFQ SampleSheet is missing usable [CustomOptions]")
                if (
                    prepare
                    and initial
                    and not continuation
                    and not (resume and stage == "analysis")
                ):
                    _prepare_workflow(cfg, store, current)
                    project_holds.save_config(cfg, store)
                if initial and stage != "demultiplexing":
                    log.info("Checking FASTQ manifests before %s: %s", stage, run_id)
                    bcl2fastq_pipeline.afterFastq.md5sum_worker(cfg, store=store)
                if stage == "demultiplexing":
                    log.info("Starting demultiplexing: %s", run_id)
                    with processing_times.measure(store, run_id, "demultiplexing"):
                        tool, version = bcl2fastq_pipeline.makeFastq.bcl2fq()
                        bcl2fastq_pipeline.makeFastq.rename_fastqs()
                    before_early = time.monotonic()
                    sequencing_delivery.record_conversion(
                        cfg,
                        store,
                        tool,
                        version,
                        run_time=str(datetime.timedelta(seconds=before_early - processing_started)),
                    )
                    sequencing_delivery.ensure_report(
                        cfg,
                        store,
                        run_id,
                        run_time=str(datetime.timedelta(seconds=before_early - processing_started)),
                    )
                    if not getattr(cfg.run, "selected_projects", None):
                        notification_delivery.deliver_pending(cfg, store, run_id, kind="sequencing")
                    bcl2fastq_pipeline.afterFastq.md5sum_worker(cfg, force=True, store=store)
                    store.complete_stage(
                        run_id,
                        stage,
                        {"tool": tool, "version": version},
                    )
                elif stage == "analysis":
                    batch = project_holds.admit(store, run_id)
                    cfg.run.batch_projects = set(batch["project_batch"]["projects"])
                    if not cfg.run.batch_projects:
                        project_holds.advance(store, run_id)
                        continue
                    # Conversion, raw QC statistics and project checksums are
                    # durable before unlinking. Fail/retry at this boundary,
                    # preserving completed demultiplexing and early QC/mail.
                    undetermined_fastqs.cleanup(cfg.output_path)
                    log.info("Starting analysis: %s", run_id)
                    with cfg.run.project_lifecycle.measure_batch("analysis") as timer:
                        cfg.run.project_lifecycle.analysis_timer = timer
                        if resume:
                            workdirs = bcl2fastq_pipeline.afterFastq.analysis_steps(resume=resume)
                        else:
                            workdirs = bcl2fastq_pipeline.afterFastq.analysis_steps()
                    store.complete_stage(
                        run_id,
                        stage,
                        {
                            "workflow": cfg.run.pipeline,
                            "project_workflows": dict(getattr(cfg.run, "project_workflows", {})),
                            "workdirs": workdirs or {},
                            "project_schedule": project_scheduling.completed_analysis_plan(
                                cfg, store.read(run_id)
                            ),
                        },
                    )
                elif stage == "reporting":
                    log.info("Starting reporting: %s", run_id)
                    with cfg.run.project_lifecycle.measure_batch("reporting"):
                        projects = _run_reporting(cfg, start_time)
                        if projects is None:
                            projects = current["projects"]
                        legacy_qc = None
                        legacy_summary = cfg.output_path / "Stats/sequencing_qc/summary.json"
                        if not current.get("sequencing_qc") and legacy_summary.is_file():
                            legacy_qc = json.loads(legacy_summary.read_text())
                        analysis_summary = analysis_qc.collect(cfg, projects)
                    timed = store.read(run_id)
                    payload = notifications.make_payload(
                        cfg,
                        "processed",
                        projects=projects,
                        processing_timing=processing_times.snapshot(timed),
                        analysis_qc=analysis_summary,
                        sequencing_qc=legacy_qc,
                    )
                    late_seconds = timed["processing_timings"]["reporting"][-1]["duration_seconds"]
                    early = store.read(run_id).get("sequencing_qc", {})
                    early_seconds = (
                        early.get("duration_seconds")
                        if early.get("status") == "completed"
                        else None
                    )
                    store.complete_stage(
                        run_id,
                        stage,
                        {
                            "analysis_reporting_duration_seconds": late_seconds,
                            "sequencing_qc_duration_seconds": early_seconds,
                            "duration_seconds": late_seconds + (early_seconds or 0),
                        },
                        notification=(
                            None
                            if cfg.run.project_lifecycle.analysis_committed
                            else {"kind": "processed", "payload": payload}
                        ),
                    )
                elif stage == "finalization":
                    if current.get("project_controls"):
                        batch = project_holds.admit(store, run_id)
                        cfg.run.batch_projects = set(batch["project_batch"]["projects"])
                        if not cfg.run.batch_projects:
                            if project_holds.unfinished(batch):
                                project_holds.advance(store, run_id)
                                continue
                            # A prior project commit can survive a failed state
                            # durability check. Reconcile inventory/completion
                            # without starting another archive or waiting loop.
                            cfg.run.batch_projects = set(requested_projects or batch["projects"])
                    log.info("Starting finalization: %s", run_id)
                    bcl2fastq_pipeline.afterFastq.finalize(store=store)
                    if cfg.run.project_lifecycle.delivery_mode:
                        cfg.run.project_lifecycle.complete_flowcell()
                        notification_delivery.deliver_pending(cfg, store, run_id, kind="sequencing")
                        continue
                    selected = getattr(cfg.run, "selected_projects", None)
                    projects = (
                        sorted(selected)
                        if selected
                        else bcl2fastq_pipeline.findFlowCells.markFinished()
                    )
                    snapshots = analysis_snapshots.prepare(store.read(run_id), projects)
                    if project_corrections.current(store.read(run_id)):
                        project_corrections.publish(store, run_id)
                        cfg.run.output_override = None
                    payload = notifications.make_payload(
                        cfg,
                        "finalized",
                        projects=projects,
                        processing_timing=processing_times.snapshot(store.read(run_id)),
                    )
                    store.complete_run(
                        run_id,
                        projects,
                        notification={"kind": "finalized", "payload": payload},
                        snapshots=snapshots,
                    )
                    project_corrections.commit_publication(store, run_id)
                    if selected:
                        bcl2fastq_pipeline.findFlowCells.markFinished()
            except Exception as error:
                try:
                    project_corrections.recover(store, run_id)
                    analysis_snapshots.recover(store, run_id)
                except Exception:
                    log.exception("Snapshot recovery deferred for %s", run_id)
                # A state write can raise on its directory fsync after the
                # atomic completion commit. Do not subsequently fail a delivery
                # whose snapshot may already have been published by recovery.
                committed = store.read(run_id)
                if stage == "finalization" and committed["status"] == "completed":
                    log.exception(
                        "Finalization was committed for %s despite a state write error", run_id
                    )
                else:
                    report_run_error(
                        cfg,
                        log,
                        f"Got an error during {stage}: {error}",
                        store=store,
                        stage=stage,
                    )
                    return

            if stage == "finalization":
                try:
                    analysis_snapshots.recover(store, run_id)
                except Exception:
                    log.exception(
                        "Analysis snapshot publication pending for %s; completed delivery "
                        "and staged snapshot preserved. BFQ will retry publication on its next scan.",
                        run_id,
                    )

            # Delivery errors (including state I/O after SMTP) must never enter
            # the processing failure path above. The intent is already durable.
            if stage == "finalization" or (
                stage == "reporting" and not getattr(cfg.run, "selected_projects", None)
            ):
                notification_delivery.deliver_pending(cfg, store, run_id)

        log.info("bfq finished processing for %s", cfg.output_path)
        cfg.run.reset()


def _processing_stages(store, run_id):
    initial = True
    while (state := store.read(run_id))["status"] == "running":
        yield initial, state["current_stage"]
        initial = False


def candidate_flowcells(cfg, store):
    """Combine instrument discoveries with explicitly queued state records."""
    completion_files = {
        "SN7001334": "ImageAnalysis_Netcopy_complete.txt",
        "NB501038": "RunCompletionStatus.xml",
        "M026575": "ImageAnalysis_Netcopy_complete.txt",
        "M03942": "ImageAnalysis_Netcopy_complete.txt",
        "M05617": "ImageAnalysis_Netcopy_complete.txt",
        "M71102": "ImageAnalysis_Netcopy_complete.txt",
        "K00251": "SequencingComplete.txt",
        "A01990": "CopyComplete.txt",
        "MN00686": "CopyComplete.txt",
    }
    candidates = {}
    for base in (cfg.static.paths.nova_base_dir, cfg.static.paths.ekista_base_dir):
        for machine, finish_file in completion_files.items():
            for completion in base.glob(f"*_{machine}_*/{finish_file}"):
                candidates[completion.parent.name] = completion.parent

    # Explicitly queued state remains discoverable even if its completion marker
    # is no longer visible. JSON is authoritative, so its source path wins.
    for state in store.list_states():
        if state["status"] in {"queued", "running"}:
            candidates[state["run_id"]] = Path(state["source_path"])

    return [candidates[run_id] for run_id in sorted(candidates)]


def main():
    signal.signal(signal.SIGHUP, breakSleep)

    verbosity = 2 if os.environ.get("BFQ_DEBUG", None) else 1
    setup_logging(verbosity)
    log = logging.getLogger("bfq")
    log.info("Starting bcl2fastq pipeline")

    PipelineConfig.load("/config/bcl2fastq.ini")

    while True:
        importlib.reload(bcl2fastq_pipeline.findFlowCells)
        importlib.reload(bcl2fastq_pipeline.makeFastq)
        importlib.reload(bcl2fastq_pipeline.afterFastq)
        importlib.reload(bcl2fastq_pipeline.misc)

        cfg = PipelineConfig.get()
        if not cfg:
            log.error("Unable to read configfile")
            sys.exit(1)

        store = FlowcellStateStore(cfg.static.paths.manager_dir)
        try:
            store.ensure_writable()
        except Exception:
            log.exception("Flowcell state directory is unavailable; refusing to process")
            sleep(cfg)
            continue

        project_corrections.recover_pending(store)
        analysis_snapshots.recover_pending(store)
        notification_delivery.recover_pending(cfg, store)

        for flowcell_path in candidate_flowcells(cfg, store):
            cfg.run.begin(flowcell_path, cfg.static.paths)
            log.debug("Initiate %s", flowcell_path)
            try:
                if bcl2fastq_pipeline.findFlowCells.flowCellProcessed():
                    log.debug("Already processed or not queued: %s", flowcell_path)
                    cfg.run.reset()
                    continue
            except Exception:
                log.exception("Flowcell discovery failed for %s", flowcell_path)
                cfg.run.reset()
                continue

            try:
                _run_state_backed_flowcell(cfg, store, log, prepare=True)
            except ExecutionLeaseError:
                log.info("Skipping active flowcell %s", cfg.run.run_id)
                cfg.run.reset()
            except StateConflictError as error:
                log.error("Cannot prepare %s: %s", cfg.run.run_id, error)
                cfg.run.reset()
            except Exception as error:
                state = store.read(cfg.run.run_id)
                stage = state["current_stage"]
                report_run_error(
                    cfg,
                    log,
                    f"Got an unexpected error during {stage}: {error}",
                    store=store,
                    stage=stage,
                )

        sleep(cfg)


if __name__ == "__main__":
    main()
