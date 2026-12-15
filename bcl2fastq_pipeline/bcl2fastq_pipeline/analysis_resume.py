"""Validate and bind an explicit reuse of an existing analysis context.

Domain validation stays in gcf-tools. These checks establish BFQ ownership,
input lineage and immutable execution inputs between preview, queue and launch.
"""

import hashlib
import json
import re

from pathlib import Path

import yaml

from bcl2fastq_pipeline import analysis_snapshots, preflight
from bcl2fastq_pipeline.state import StateConflictError


def _fail(detail):
    raise StateConflictError(
        f"Cannot resume analysis: {detail}. Restore/correct the retained context and curated "
        "inputs, then preview again; use an ordinary analysis rerun to rebuild it."
    )


def _yaml(path):
    try:
        value = yaml.safe_load(path.read_text())
    except (OSError, ValueError, yaml.YAMLError) as error:
        _fail(f"cannot read {path}: {error}")
    if not isinstance(value, dict):
        _fail(f"expected a mapping in {path}")
    return value


def _digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def _files(root, paths):
    """Hash effective source bytes, including local edits; do not hash scientific data."""
    result = {}
    for path in paths:
        if path.is_dir():
            children = sorted(path.rglob("*"))
        else:
            children = [path]
        for child in children:
            relative = child.relative_to(root)
            if ".git" in relative.parts or "__pycache__" in relative.parts:
                continue
            if child.is_symlink():
                _fail(f"symlink in execution inputs: {child}")
            if child.is_file():
                result[str(relative)] = _digest(child)
    return result


def _retained_files(work, config, workflow):
    from configmaker.libprep import LibprepConfig  # noqa: PLC0415

    source = work / "src/gcf-workflows"
    entry = source / workflow / f"{workflow}.smk"
    launcher = work / "Snakefile"
    reader = source / "project.smk"
    kit = source / "libprep.config"
    for path in (launcher, entry, reader, kit):
        if not path.is_file() or path.resolve() != path:
            _fail(f"missing or symlinked execution input {path}")

    # Permit comments and whitespace edits, but never execute a historical
    # launcher, another config file or a workflow outside this source copy.
    text = re.sub(r"(?m)#.*$", "", launcher.read_text())
    include = re.escape(entry.relative_to(work).as_posix())
    if not re.fullmatch(
        rf"""\s*configfile:\s*(['"])config\.yaml\1\s+include:\s*(['"]){include}\2\s*""",
        text,
    ):
        _fail(f"expected current config.yaml and {workflow} launcher in {launcher}")
    if not re.search(
        r"""(?m)^include:\s*['"]\.\./project\.smk['"]""", entry.read_text()
    ) or not re.search(r"(?m)^SAMPLE_ROWS\s*=\s*read_project\(", reader.read_text()):
        _fail(f"retained workflow {entry} must load the project format 1 reader")
    selected = LibprepConfig.load(kit).select(config.get("libprepkit"), config["read_geometry"])
    if "libprep_selection" in config:
        recorded = config["libprep_selection"]
        if not isinstance(recorded, dict) or any(
            recorded.get(k) != value for k, value in selected.diagnostics().items() if k != "source"
        ):
            _fail(f"retained library preparation selection disagrees with {kit}")
    paths = [work / name for name in (analysis_snapshots.MARKER, "samples.tsv", "config.yaml")]
    paths.extend([launcher, source])
    if (work / "inputs").is_symlink():
        _fail("symlinked retained inputs")
    if (work / "inputs").exists():
        paths.append(work / "inputs")
    return _files(work, paths)


def _owned_links(work, config, output, project, run):
    from configmaker.configmaker import find_fastq_md5sums  # noqa: PLC0415
    from configmaker.project_format import discover_read_sets  # noqa: PLC0415

    directory = Path(config.get("fastq_dir", "data/raw/fastq"))
    raw = work / directory
    if (
        directory.is_absolute()
        or ".." in directory.parts
        or not directory.parts
        or raw.resolve() != raw
        or not raw.is_dir()
    ):
        _fail(f"expected FASTQ link directory within retained workdir: {raw}")
    folder = output / project
    if not folder.is_dir() or folder.is_symlink() or output.name != run:
        _fail(f"invalid run/project FASTQ directory {folder}")
    checksums = find_fastq_md5sums([output], [project]) or {}
    links = {}
    for sample, values in config["samples"].items():
        discovered = discover_read_sets(folder, sample)
        sets = values["read_sets"]
        if len(sets) != len(discovered):
            _fail(f"{sample} read sets do not cover FASTQs in {folder}")
        for index, (record, expected) in enumerate(zip(sets, discovered, strict=True)):
            label = f"{sample}.read_sets[{index}]"
            for field in ("run", "flowcell_id", "project_id", "lane"):
                if record.get(field) != expected.get(field):
                    _fail(f"{label} missing or inconsistent {field}")
            if record["reads"].keys() != expected["reads"].keys():
                _fail(f"{label} mate/index roles differ from discovered reads")
            for role, read in record["reads"].items():
                path = raw / read["path"]
                relative = expected["reads"][role]["path"]
                target = output.parent / relative
                if (
                    path.parent.resolve() != path.parent
                    or not path.is_symlink()
                    or path.resolve(strict=True) != target
                    or not target.is_file()
                ):
                    _fail(f"{label} {role} must link to {target}")
                if (
                    "md5" in read
                    and relative in checksums
                    and read["md5"].lower() != checksums[relative].lower()
                ):
                    _fail(f"{label} {role} md5 differs from the run manifest")
                stat = target.stat()
                links[str(path.relative_to(work))] = {
                    "target": str(target),
                    "size": stat.st_size,
                    "mtime_ns": stat.st_mtime_ns,
                }
    actual = {str(path) for path in folder.rglob("*.fastq.gz")}
    retained = {str(path.relative_to(work)) for path in raw.rglob("*.fastq.gz")}
    if (
        not links
        or retained != links.keys()
        or len(links) != len(actual)
        or {item["target"] for item in links.values()} != actual
    ):
        _fail(f"retained FASTQ links do not cover project {project}")
    return links


def _project(state, project, expected_samples, result):
    from configmaker.project_format import read_project  # noqa: PLC0415

    output = Path(state["output_path"]).resolve()
    recorded = state["stages"]["analysis"]["metadata"].get("workdirs", {}).get(project)
    work = (
        Path(recorded["path"])
        if recorded
        else analysis_snapshots.workdir_path(state["run_id"], project)
    ).absolute()
    if not work.is_dir() or work.is_symlink():
        _fail(f"missing or symlinked workdir {work}")
    marker = work / analysis_snapshots.MARKER
    for path in (marker, work / "config.yaml", work / "samples.tsv"):
        if not path.is_file() or path.resolve() != path:
            _fail(f"cannot read regular project file {path}")
    try:
        identity = json.loads(marker.read_text())
    except (OSError, ValueError) as error:
        _fail(f"missing ownership marker in {work}: {error}")
    if (
        not isinstance(identity, dict)
        or identity.get("run_id") != state["run_id"]
        or identity.get("project") != project
        or not isinstance(identity.get("token"), str)
        or not identity["token"]
    ):
        _fail(f"workdir belongs to a different run/project: {work}")
    if recorded and any(recorded.get(key) != identity.get(key) for key in identity):
        _fail(f"workdir ownership changed: {work}")
    config = _yaml(work / "config.yaml")
    if config.get("project_id") not in ([project], project):
        _fail(f"project_id does not match {project} in {work}/config.yaml")
    workflow = config.get("workflow")
    if not isinstance(workflow, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]*", workflow):
        _fail(f"invalid workflow in {work}/config.yaml")
    interim = config.get("interim_dir", "data/tmp")
    if (
        not isinstance(interim, str)
        or not interim
        or not (work / interim).resolve().is_relative_to(work)
    ):
        _fail(f"invalid interim directory in {work}/config.yaml")
    rows = read_project(config, work / "samples.tsv")
    if set(rows) != set(expected_samples):
        _fail(f"sample identities differ from curated inputs for {project}")
    demux = (result.forms[0].get("demux") or {}).get("data")
    if (
        "wells" in config
        or demux is not None
        or str(config.get("libprepkit")).startswith("Parse Biosciences")
    ):
        expected = {}
        if demux is not None:
            for row in demux.to_dict(orient="records"):
                expected[str(row["Sample_ID"])] = str(row["Wells"]).replace(" ", "")
        wells = config.get("wells")
        if not expected or not isinstance(wells, dict) or set(wells) != set(expected):
            _fail(f"wells IDs differ from curated Cell Multiplexing inputs for {project}")
        for key, value in wells.items():
            if (
                not isinstance(value, dict)
                or value.get("Sample_ID") != key
                or value.get("Wells") != expected[key]
            ):
                _fail(f"wells mapping differs from curated inputs for {project}/{key}")
    return {
        "identity": {**identity, "path": str(work)},
        "workflow": workflow,
        "files": _retained_files(work, config, workflow),
        "fastq_links": _owned_links(work, config, output, project, state["run_id"]),
    }


def inspect(state, *, selection=None, result=None):
    """Read-only validation used before queueing and again under the execution lease."""
    output = Path(state["output_path"])
    if selection is None:
        selection, result = preflight.require_valid_inputs(
            state["source_path"], output, state=state
        )
    if selection.multi_pair:
        if any(
            path.parent != output
            for pair in selection.pairs
            for path in (pair.sample_sheet, pair.submission_form)
        ):
            _fail("resume requires all project pairs to be curated output-side inputs")
    elif (
        selection.sample_sheet != output / "SampleSheet.csv"
        or selection.submission_form != output / "Sample-Submission-Form.xlsx"
    ):
        _fail("resume requires both canonical output-side inputs")
    planned = {entry["project_id"]: entry["sample_ids"] for entry in result.summary["projects"]}
    if not planned or (state.get("projects") and set(state["projects"]) != set(planned)):
        _fail("curated project set differs from recorded projects")
    projects = {}
    for project, sample_ids in sorted(planned.items()):
        if Path(project).name != project or not project.startswith("GCF-"):
            _fail(f"invalid project path {project!r}")
        project_result = getattr(result, "project_results", {}).get(project, result)
        try:
            projects[project] = _project(state, project, sample_ids, project_result)
        except (OSError, ValueError, RuntimeError, StateConflictError) as error:
            _fail(f"{project}: {error}")
    workflows = {entry["workflow"] for entry in projects.values()}
    if len(workflows) != 1 and not selection.multi_pair:
        _fail("projects disagree on retained workflow")
    paths = (
        [path for pair in selection.pairs for path in (pair.sample_sheet, pair.submission_form)]
        if selection.multi_pair
        else [selection.sample_sheet, selection.submission_form]
    )
    return {
        "project_format": 1,
        "mode": "resume",
        "workflow": next(iter(workflows)) if len(workflows) == 1 else None,
        **(
            {
                "project_workflows": {
                    project: entry["workflow"] for project, entry in projects.items()
                }
            }
            if selection.multi_pair
            else {}
        ),
        "projects": projects,
        "inputs": {str(path): _digest(path) for path in paths},
    }


def verify(expected, current):
    if expected != current:
        projects = ", ".join(current["projects"])
        _fail(
            f"{projects}: execution inputs changed since preview/queue. Preview and queue the current context again"
        )


def print_plan(context):
    print("Analysis mode: resume (preserve files; Snakemake decides scientific reruns)")
    print(
        "State: analysis queued; reporting/finalization pending; supersede downstream notifications"
    )
    print("Manager preview only; this does not run a Snakemake DAG dry run.")
    for project, entry in context["projects"].items():
        work = entry["identity"]["path"]
        print(f"  {project}: {work}; workflow={entry['workflow']}")
        print(
            f"    Reuse format 1 {work}/config.yaml, samples.tsv, Snakefile, src/gcf-workflows/, data/, .snakemake/"
        )
    print("After analysis: refresh BFQ reports, then rebuild delivery archives/checksums.")
