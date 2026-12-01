import ast
import subprocess
import sys

from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock

import pytest
import yaml

from bcl2fastq_pipeline.state import FlowcellStateStore, apply_cleanup, cleanup_plan, new_state
from configmaker.libprep import LibprepConfig
from test_state_integration import RUN_ID, configured_bfq, write_inputs

from bcl2fastq_pipeline import afterFastq, makeFastq, sequencing_qc, tenx_demultiplexing


@pytest.fixture(autouse=True)
def configured_container_versions(monkeypatch):
    versions = {
        "bcl-convert": "4.2.4",
        "bcl2fastq": "2.20.0",
        "cellranger": "10.1.0",
        "cellranger-mkfastq": "7.2.0",
        "cellranger-atac-mkfastq": "2.0.0",
        "spaceranger-mkfastq": "1.3.0",
        "cellranger-atac": "2.2.0",
        "spaceranger": "4.0.1",
    }
    monkeypatch.setattr(makeFastq, "image_version", versions.__getitem__)


def test_configured_commands_are_split_without_losing_quoted_values():
    assert afterFastq.command_args(
        "/opt/tools/multiqc", "--title 'Project with spaces' --force"
    ) == ["/opt/tools/multiqc", "--title", "Project with spaces", "--force"]


@pytest.mark.parametrize(
    ("options", "expected"),
    [
        (None, ["--no-lane-splitting", "true"]),
        ("", []),
        (
            "--no-lane-splitting false --bcl-num-conversion-threads 8",
            ["--no-lane-splitting", "false", "--bcl-num-conversion-threads", "8"],
        ),
        (
            "--tiles 'tile with spaces;not-a-command'",
            ["--tiles", "tile with spaces;not-a-command"],
        ),
    ],
)
def test_bcl_convert_keeps_dynamic_paths_as_single_arguments(
    tmp_path, monkeypatch, options, expected
):
    flowcell_path = tmp_path / "flowcell with spaces;not-a-command"
    (flowcell_path / "InterOp").mkdir(parents=True)
    output_path = tmp_path / "output with spaces;not-a-command"
    output_path.mkdir()
    log_dir = tmp_path / "logs"
    log_dir.mkdir()
    sample_sheet = flowcell_path / "SampleSheet with spaces.csv"
    sample_sheet.write_text("[Data]\n")

    cfg = SimpleNamespace(
        output_path=output_path,
        run=SimpleNamespace(
            flowcell_path=flowcell_path,
            sample_sheet=sample_sheet,
            libprep="Illumina DNA Prep",
            run_id=flowcell_path.name,
        ),
        static=SimpleNamespace(
            paths=SimpleNamespace(log_dir=log_dir),
            commands={} if options is None else {"bcl-convert_options": options},
        ),
    )
    check_call = Mock()
    monkeypatch.setattr(makeFastq.PipelineConfig, "get", Mock(return_value=cfg))
    monkeypatch.setattr(makeFastq.subprocess, "check_call", check_call)
    monkeypatch.delenv("FORCE_BCL2FASTQ", raising=False)
    assert makeFastq.bcl2fq() == ["bcl-convert", "4.2.4"]

    command = check_call.call_args.args[0]
    assert command[0] == "bcl-convert"
    assert command[command.index("--bcl-input-directory") + 1] == str(flowcell_path)
    assert command[command.index("--output-directory") + 1] == str(output_path)
    assert command[command.index("--sample-sheet") + 1] == str(sample_sheet)
    start = command.index("--bcl-sampleproject-subdirectories") + 2
    assert command[start:] == [*expected, "--output-legacy-stats", "true"]
    assert "shell" not in check_call.call_args.kwargs


def test_demultiplex_failure_raises_with_log_tail(tmp_path, monkeypatch):
    flowcell_path = tmp_path / "flowcell"
    (flowcell_path / "InterOp").mkdir(parents=True)
    (flowcell_path / "SampleSheet.csv").write_text("[Data]\n")
    output_path = tmp_path / "output"
    output_path.mkdir()
    log_dir = tmp_path / "logs"
    log_dir.mkdir()
    cfg = SimpleNamespace(
        output_path=output_path,
        run=SimpleNamespace(
            flowcell_path=flowcell_path,
            sample_sheet=flowcell_path / "SampleSheet.csv",
            libprep="Illumina DNA Prep",
            run_id=flowcell_path.name,
        ),
        static=SimpleNamespace(
            paths=SimpleNamespace(log_dir=log_dir),
            commands={},
        ),
    )

    def fail_demultiplexing(command, stdout, **_kwargs):
        stdout.write("\n".join(f"diagnostic line {line}" for line in range(60)))
        stdout.flush()
        raise subprocess.CalledProcessError(134, command)

    monkeypatch.setattr(makeFastq.PipelineConfig, "get", Mock(return_value=cfg))
    monkeypatch.setattr(makeFastq.subprocess, "check_call", fail_demultiplexing)
    monkeypatch.delenv("FORCE_BCL2FASTQ", raising=False)

    with pytest.raises(RuntimeError) as error:
        makeFastq.bcl2fq()

    message = str(error.value)
    assert "exit code 134" in message
    assert str(log_dir / "flowcell.log") in message
    assert "diagnostic line 59" in message
    assert "diagnostic line 9" not in message
    assert isinstance(error.value.__cause__, subprocess.CalledProcessError)


def test_bcl2fastq_barcode_collision_retry_is_preserved(tmp_path, monkeypatch):
    flowcell_path = tmp_path / "flowcell"
    (flowcell_path / "InterOp").mkdir(parents=True)
    (flowcell_path / "SampleSheet.csv").write_text("[Data]\n")
    output_path = tmp_path / "output"
    output_path.mkdir()
    log_dir = tmp_path / "logs"
    log_dir.mkdir()
    cfg = SimpleNamespace(
        output_path=output_path,
        run=SimpleNamespace(
            flowcell_path=flowcell_path,
            sample_sheet=flowcell_path / "SampleSheet.csv",
            libprep="Illumina DNA Prep",
            run_id=flowcell_path.name,
        ),
        static=SimpleNamespace(
            paths=SimpleNamespace(log_dir=log_dir),
            commands={"bcl2fastq_options": "--no-lane-splitting"},
        ),
    )
    calls = []

    def collision_then_success(command, stdout, **_kwargs):
        calls.append(command.copy())
        if len(calls) == 1:
            stdout.write("<bcl2fastq::layout::BarcodeCollisionError>\n")
            stdout.flush()
            raise subprocess.CalledProcessError(1, command)
        stdout.write("retry succeeded\n")

    monkeypatch.setattr(makeFastq.PipelineConfig, "get", Mock(return_value=cfg))
    monkeypatch.setattr(makeFastq.subprocess, "check_call", collision_then_success)
    monkeypatch.setenv("FORCE_BCL2FASTQ", "True")

    assert makeFastq.bcl2fq() == ["bcl2fastq", "2.20.0"]

    assert len(calls) == 2
    assert "--barcode-mismatches" not in calls[0]
    assert calls[1][-2:] == ["--barcode-mismatches", "0"]
    log_content = (log_dir / "flowcell.log").read_text()
    assert "BarcodeCollisionError" in log_content
    assert "Retrying with --barcode-mismatches 0" in log_content
    assert "retry succeeded" in log_content


def test_force_bcl2fastq_ignores_legacy_executable_setting(tmp_path, monkeypatch):
    flowcell_path = tmp_path / "flowcell"
    (flowcell_path / "InterOp").mkdir(parents=True)
    (flowcell_path / "SampleSheet.csv").write_text("[Data]\n")
    output_path = tmp_path / "output"
    output_path.mkdir()
    log_dir = tmp_path / "logs"
    log_dir.mkdir()
    cfg = SimpleNamespace(
        output_path=output_path,
        run=SimpleNamespace(
            flowcell_path=flowcell_path,
            sample_sheet=flowcell_path / "SampleSheet.csv",
            libprep="Illumina DNA Prep",
            run_id=flowcell_path.name,
        ),
        static=SimpleNamespace(
            paths=SimpleNamespace(log_dir=log_dir),
            commands={
                "bcl2fastq": "/legacy/custom/bcl2fastq",
                "bcl2fastq_options": "--no-lane-splitting -p 8",
                "bcl-convert_options": "--bcl-num-conversion-threads 99",
            },
        ),
    )
    check_call = Mock()
    monkeypatch.setattr(makeFastq.PipelineConfig, "get", Mock(return_value=cfg))
    monkeypatch.setattr(makeFastq.subprocess, "check_call", check_call)
    monkeypatch.setenv("FORCE_BCL2FASTQ", "True")

    assert makeFastq.bcl2fq() == ["bcl2fastq", "2.20.0"]

    command = check_call.call_args.args[0]
    assert command[:4] == ["bcl2fastq", "--no-lane-splitting", "-p", "8"]
    assert "/legacy/custom/bcl2fastq" not in command
    assert "--bcl-num-conversion-threads" not in command


@pytest.mark.parametrize(
    ("libprep", "executable", "version"),
    [
        (
            "10X Genomics Chromium Single Cell 3p GEM Library & Gel Bead Kit v3",
            "cellranger",
            "7.2.0",
        ),
        (
            "10X Genomics Chromium Next GEM Single Cell ATAC Library & Gel Bead Kit v1.1",
            "cellranger-atac",
            "2.0.0",
        ),
        (
            "10X Genomics Visium Spatial Gene Expression Slide & Reagents Kit",
            "spaceranger",
            "1.3.0",
        ),
    ],
)
def test_10x_demultiplexing_ignores_legacy_executable_settings(
    tmp_path, monkeypatch, libprep, executable, version
):
    flowcell_path = tmp_path / "flowcell"
    (flowcell_path / "InterOp").mkdir(parents=True)
    output_path = tmp_path / "output"
    output_path.mkdir()
    log_dir = tmp_path / "logs"
    log_dir.mkdir()
    cfg = SimpleNamespace(
        output_path=output_path,
        run=SimpleNamespace(
            flowcell_path=flowcell_path,
            sample_sheet=flowcell_path / "SampleSheet.csv",
            libprep=libprep,
            run_id=flowcell_path.name,
        ),
        static=SimpleNamespace(
            paths=SimpleNamespace(log_dir=log_dir, output_dir=output_path.parent),
            commands={
                "cellranger_mkfastq": "/legacy/custom/cellranger mkfastq",
                "cellranger_atac_mkfastq": "/legacy/custom/cellranger-atac mkfastq",
                "cellranger_spatial_mkfastq": "/legacy/custom/spaceranger mkfastq",
                "cellranger_mkfastq_options": "--jobmode=local --localcores=8",
            },
        ),
    )
    cfg.run.sample_sheet.write_text(
        f"[CustomOptions]\nLibprep,{libprep}\nDemultiplexer,mkfastq\n"
        "[Data]\nSample_ID,Sample_Project,index\nlibrary-A,GCF-2099-001,SI-GA-A1\n"
    )
    (output_path / "Sample-Submission-Form.xlsx").write_bytes(b"mocked metadata")
    profiles = tmp_path / "demultiplexing.config"
    profiles.write_text(
        yaml.safe_dump(
            {
                "schema_version": 1,
                "bcl_convert_versions": ["4.2.4"],
                "profiles": {
                    "legacy": {
                        "kits": [libprep],
                        "assay": "legacy",
                        "default_backend": "mkfastq",
                        "legacy_tool": executable + "-mkfastq",
                    }
                },
            }
        )
    )
    monkeypatch.setattr(tenx_demultiplexing, "AUTHORITATIVE_PROFILES", profiles)
    monkeypatch.setattr(makeFastq, "resolve_image", lambda tool: f"example/{executable}:{version}")
    check_call = Mock()
    monkeypatch.setattr(makeFastq.PipelineConfig, "get", Mock(return_value=cfg))
    monkeypatch.setattr(makeFastq.subprocess, "check_call", check_call)

    assert makeFastq.bcl2fq() == [f"{executable} mkfastq", version]

    command = check_call.call_args.args[0]
    assert command[:3] == ["bfq-container", executable + "-mkfastq", "mkfastq"]
    assert all(not argument.startswith("/legacy/") for argument in command)


def test_multiqc_compatibility_entry_point_does_not_need_analysis_config(tmp_path, monkeypatch):
    cfg = SimpleNamespace(output_path=tmp_path)
    generate = Mock(return_value={"projects": ["GCF-2026-001"]})
    monkeypatch.setattr(sequencing_qc, "generate", generate)
    assert afterFastq.multiqc_stats(cfg) == ["GCF-2026-001"]
    generate.assert_called_once_with(cfg)


@pytest.mark.parametrize("restart", [False, True])
def test_archive_commands_expand_inputs_without_shell_globbing(tmp_path, monkeypatch, restart):
    output_path = tmp_path / "output with spaces;not-a-command"
    project = "GCF-2026-001 project;not-a-command"
    (output_path / project).mkdir(parents=True)
    (output_path / "Stats").mkdir()
    (output_path / "Reports").mkdir()
    (output_path / "Undetermined lane_R1.fastq.gz").touch()
    sequencer_report = output_path / "sequencer_stats_GCF-2026-001_GCF-2026-002_260923.html"
    sequencer_report.write_text("<html>Sequencing QC</html>")
    (output_path / f"{project}_samplesheet.tsv").touch()
    (output_path / "SampleSheet.csv").touch()
    (output_path / "Sample-Submission-Form.xlsx").touch()
    (output_path / f"md5sum_{project}_fastq.txt").touch()

    work_root = tmp_path / "work root"
    qc_dir = work_root / f"{project}_260923" / "data" / "tmp" / "rnaseq" / "bfq"
    qc_dir.mkdir(parents=True)

    cfg = SimpleNamespace(
        output_path=output_path,
        static=SimpleNamespace(paths=SimpleNamespace(log_dir=tmp_path / "logs")),
        run=SimpleNamespace(
            run_id="260923_A01990_0001_ABC",
            sensitive=False,
            libprep="RNA-seq",
            pipeline="rnaseq",
        ),
    )
    run_logged_command = Mock()
    monkeypatch.setattr(afterFastq, "get_project_names", Mock(return_value={project}))
    monkeypatch.setattr(afterFastq, "get_project_dirs", Mock(return_value=set()))
    monkeypatch.setattr(afterFastq, "run_logged_command", run_logged_command)
    monkeypatch.setenv("TMPDIR", str(work_root))

    if restart:
        apply_cleanup(cleanup_plan(output_path, "finalization"))
    afterFastq.archive_worker(cfg)

    # Every input passed to the archiver must survive restart cleanup.
    for call in run_logged_command.call_args_list:
        assert all(Path(path).exists() for path in call.args[0][3:] if not path.startswith("-xr!"))

    fastq_command = run_logged_command.call_args_list[0].args[0]
    qc_command = run_logged_command.call_args_list[1].args[0]
    assert fastq_command[:2] == ["7za", "a"]
    assert str(output_path / "Undetermined lane_R1.fastq.gz") in fastq_command
    assert str(output_path / project) in fastq_command
    assert str(sequencer_report) in fastq_command
    assert qc_command == [
        "7za",
        "a",
        str(output_path / f"QC_{project}_260923.7za"),
        *afterFastq.undetermined_fastqs.archive_exclusions(),
        str(qc_dir),
    ]
    assert all("shell" not in call.kwargs for call in run_logged_command.call_args_list)


def test_archive_md5_uses_file_handles_instead_of_redirection(tmp_path, monkeypatch):
    archive = tmp_path / "archive with spaces;not-a-command.7za"
    archive.write_bytes(b"archive")

    def write_checksum(command, stdout, cwd):
        stdout.write(f"checksum  {archive.name}\n")

    check_call = Mock(side_effect=write_checksum)
    monkeypatch.setattr(afterFastq.subprocess, "check_call", check_call)

    afterFastq.md5sum_archive(archive)

    assert check_call.call_args.args[0] == ["md5sum", archive.name]
    assert check_call.call_args.kwargs["cwd"] == archive.parent
    assert "shell" not in check_call.call_args.kwargs
    assert (tmp_path / "md5sum_archive with spaces;not-a-command_archive.txt").exists()


def test_fastq_md5_generation_handles_paths_with_shell_metacharacters(tmp_path, monkeypatch):
    output_path = tmp_path / "output with spaces"
    project = "GCF-2026-001 project;not-a-command"
    project_path = output_path / project
    project_path.mkdir(parents=True)
    fastqs = [project_path / "sample one_R1.fastq.gz", project_path / "sample two_R2.fastq.gz"]
    for fastq in fastqs:
        fastq.touch()

    cfg = SimpleNamespace(output_path=output_path)
    monkeypatch.setattr(afterFastq, "get_project_names", Mock(return_value={project}))
    monkeypatch.setattr(afterFastq, "get_project_dirs", Mock(return_value=set()))

    afterFastq.md5sum_worker(cfg)

    md5_file = output_path / f"md5sum_{project}_fastq.txt"
    assert md5_file.read_text().splitlines() == [
        f"d41d8cd98f00b204e9800998ecf8427e  {fastq.relative_to(output_path)}" for fastq in fastqs
    ]


@pytest.mark.parametrize("gpu", ["0", "1"])
def test_workflow_commands_keep_config_values_as_single_arguments(tmp_path, monkeypatch, gpu):
    monkeypatch.setenv("BFQ_GPU", gpu)
    output_path = tmp_path / "output with spaces;not-a-command"
    output_path.mkdir()
    work_root = tmp_path / "workflow cache with spaces"
    project = "GCF-2026-001 project;not-a-command"
    cfg = SimpleNamespace(
        output_path=output_path,
        static=SimpleNamespace(paths=SimpleNamespace(log_dir=tmp_path / "logs")),
        run=SimpleNamespace(
            run_id="260923_A01990_0001_ABC",
            libprep="RNA prep;not-a-command",
            pipeline="rnaseq",
        ),
    )

    def write_config(_command, cwd):
        (cwd / "config.yaml").write_text("workflow: rnaseq\n")

    check_call = Mock(side_effect=write_config)
    run_logged_command = Mock()
    monkeypatch.setattr(afterFastq, "get_project_names", Mock(return_value={project}))
    monkeypatch.setattr(afterFastq, "get_project_dirs", Mock(return_value=set()))
    monkeypatch.setattr(
        afterFastq, "require_sequencer", Mock(return_value="Nova Seq;not-a-command")
    )
    monkeypatch.setattr(afterFastq.shutil, "copytree", Mock())
    monkeypatch.setattr(afterFastq.shutil, "copy2", Mock())
    monkeypatch.setattr(afterFastq.subprocess, "check_call", check_call)
    monkeypatch.setattr(afterFastq, "run_logged_command", run_logged_command)
    monkeypatch.setenv("TMPDIR", str(work_root))
    monkeypatch.setenv("SINGULARITY_CACHEDIR", str(tmp_path / "cache with spaces"))

    selection = LibprepConfig("test", b"RNA prep;not-a-command PE: {workflow: rnaseq}").select(
        cfg.run.libprep, [150, 150]
    )
    monkeypatch.setattr(afterFastq, "select_workflow", lambda _cfg: selection)
    afterFastq.full_align(cfg)

    configmaker_command = check_call.call_args_list[0].args[0]
    snakemake_command = run_logged_command.call_args.args[0]
    assert ("--singularity-args=--nv" in snakemake_command) == (gpu == "1")
    assert configmaker_command[configmaker_command.index("--libkit") + 1] == cfg.run.libprep
    assert configmaker_command[configmaker_command.index("--machine") + 1] == (
        "Nova Seq;not-a-command"
    )
    assert snakemake_command[snakemake_command.index("--singularity-prefix") + 1] == str(
        tmp_path / "cache with spaces"
    )
    assert all("shell" not in call.kwargs for call in check_call.call_args_list)
    assert "shell" not in run_logged_command.call_args.kwargs
    assert run_logged_command.call_args.kwargs["log_path"] == (
        tmp_path / "logs" / f"{cfg.run.run_id}_{project}_snakemake.log"
    )


def test_logged_command_preserves_output_and_raises_with_tail(tmp_path, capsys):
    command = [
        sys.executable,
        "-c",
        (
            "import os, sys; "
            "assert os.isatty(sys.stdout.fileno()); "
            "print('standard output'); "
            "print('\\033[31mworkflow error\\033[0m', file=sys.stderr); "
            "sys.exit(3)"
        ),
    ]
    log_path = tmp_path / "snakemake.log"

    with pytest.raises(subprocess.CalledProcessError) as error:
        afterFastq.run_logged_command(command, cwd=tmp_path, log_path=log_path)

    assert error.value.returncode == 3
    assert set(error.value.output.splitlines()) == {"standard output", "workflow error"}
    assert log_path.read_text() == error.value.output
    console_output = capsys.readouterr().out
    assert "\x1b[31mworkflow error\x1b[0m" in console_output
    assert "\x1b[" not in error.value.output


def test_python_sources_do_not_enable_shell_execution():
    repository_root = Path(__file__).parents[1]
    source_paths = list((repository_root / "bcl2fastq_pipeline").rglob("*.py"))
    for source_path in source_paths:
        if "build" in source_path.relative_to(repository_root).parts:
            continue
        tree = ast.parse(source_path.read_text(encoding="utf-8"), filename=str(source_path))
        for node in ast.walk(tree):
            if not isinstance(node, ast.Call):
                continue
            for keyword in node.keywords:
                assert not (
                    keyword.arg == "shell"
                    and isinstance(keyword.value, ast.Constant)
                    and keyword.value.value is True
                ), f"shell=True remains in {source_path}:{node.lineno}"


def test_reporting_keeps_valid_early_report(tmp_path, monkeypatch):
    cfg, source, output = configured_bfq(tmp_path)
    write_inputs(output)
    store = FlowcellStateStore(cfg.static.paths.manager_dir)
    state = new_state(RUN_ID, source, output, origin="new", start_stage="demultiplexing", cfg=cfg)
    store.create(state)
    store.begin_attempt(RUN_ID)
    store.record_demultiplexing_execution(RUN_ID, "bcl-convert", "4", {})
    generate = Mock(side_effect=AssertionError("Must not generate early QC during later reporting"))
    monkeypatch.setattr(afterFastq, "multiqc_stats", generate)
    assert afterFastq.reporting_steps() == []
    assert (output / "bcl2fastq.ini").exists()
    generate.assert_not_called()
