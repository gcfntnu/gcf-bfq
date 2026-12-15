"""Offline, synthetic suite check. Run with BFQ's prepared interpreter.

The workflows environment supplies the installed Snakemake and report packages.
No workflow jobs, external datasets, SMTP or image operations are needed.
"""

import argparse
import csv
import hashlib
import os
import runpy
import smtplib
import subprocess
import sys
import tempfile

from pathlib import Path
from unittest.mock import Mock

import yaml

from bcl2fastq_pipeline.state import StateConflictError
from configmaker import project_format
from configmaker.validation import validate_inputs

from bcl2fastq_pipeline import afterFastq, analysis_resume, analysis_snapshots, preflight


def revision(path):
    return subprocess.check_output(["git", "-C", path, "rev-parse", "HEAD"], text=True).strip()


def expected_sheet(batch, combined):
    header = ["Sample_ID", "Submitted_Dose", "Concentration"]
    if batch:
        header.append("Src_Sample_ID")
    header.extend(
        [
            "Submitted_Literal",
            "Submitted_Batch",
            "Customer_Comments",
            "Submitted_Typed",
            "Fragment_SD",
        ]
    )
    result = [header]
    for sid, text, sd in (
        ("sample1", "010", "200"),
        ("001", "1.50", ""),
        ("1", "true", "20.0"),
        ("control", "<5", "<5"),
    ):
        for source in ("AB" if batch else "B") if combined and sid == "sample1" else "A":
            key = f"{sid}_{source}" if batch else sid
            note = 'α "quoted"\tfield' if sid == "sample1" else ""
            result.append(
                [
                    key,
                    text,
                    "20.0",
                    *([sid] if batch else []),
                    text,
                    "batch-" + source,
                    note,
                    "true",
                    sd,
                ]
            )
    return result


def check_reads(config, runs, projects, batch, merged):
    paired = len(config["read_geometry"]) == 2
    for sample, entry in config["samples"].items():
        sid = sample.rsplit("_", 1)[0] if batch else sample
        expected = []
        for index, run in enumerate(runs):
            fc = run.name.split("_")[-1]
            if (batch and not sample.endswith("_" + fc)) or (index and sid != "sample1"):
                continue
            lanes = (
                [None] if merged or sid != "sample1" else (["L001"] if index else ["L001", "L002"])
            )
            for lane in lanes:
                reads = {}
                for role in [
                    "R1",
                    *(["R2"] if paired else []),
                    *(["I1"] if lane == "L002" else []),
                ]:
                    name = (
                        f"{sid}_S1_{lane}_{role}_001.fastq.gz" if lane else f"{sid}_{role}.fastq.gz"
                    )
                    target = run / projects[index] / name
                    path = str(target.relative_to(run.parent))
                    link = Path(config["fastq_dir"]) / path
                    assert link.is_symlink() and link.resolve(strict=True) == target
                    reads[role] = {"path": path}
                    if (lane, role) != ("L002", "R2"):
                        reads[role]["md5"] = hashlib.md5(target.read_bytes()).hexdigest()
                expected.append(
                    dict(
                        run=run.name,
                        flowcell_id=fc,
                        project_id=projects[index],
                        reads=reads,
                        **({"lane": lane} if lane else {}),
                    )
                )
        assert entry == {"read_sets": expected}, sample


def check_resume(work, run, project, config):
    sample_sheet, form = run / "SampleSheet.csv", run / "Sample-Submission-Form.xlsx"
    result = validate_inputs([sample_sheet], [form], [project])
    assert result.ok
    selection = preflight.InputSelection(sample_sheet, form)
    marker = analysis_snapshots.identify_workdir(work, run.name, project)
    state = {
        "run_id": run.name,
        "output_path": str(run),
        "projects": [project],
        "stages": {"analysis": {"metadata": {"workdirs": {project: marker}}}},
    }

    def inspect():
        return analysis_resume.inspect(state, selection=selection, result=result)

    context = inspect()
    assert "samples.tsv" in context["projects"][project]["files"]
    original = Path("config.yaml").read_bytes()
    for field in ("run", "project_id", "flowcell_id"):
        record = config["samples"]["sample1"]["read_sets"][-1]
        value = record.pop(field)
        project_format.read_project(config)
        Path("config.yaml").write_text(yaml.safe_dump(config))
        try:
            inspect()
        except StateConflictError as error:
            assert field in str(error)
        else:
            raise AssertionError(f"BFQ accepted missing {field}")
        record[field] = value
    Path("config.yaml").write_bytes(original)
    analysis_resume.verify(context, inspect())


def check_case(work, runs, batch, merged, args):
    work.mkdir()
    os.chdir(work)
    src = work / "src/gcf-workflows"
    subprocess.run(
        ["git", "clone", "--quiet", "--no-hardlinks", "--single-branch", args.workflows, src],
        check=True,
    )
    assert revision(src) == revision(args.workflows)
    kit = src / "libprep.config"
    digest = hashlib.sha256(kit.read_bytes()).hexdigest()
    projects = args.fixture["PROJECTS"][: len(runs)]
    command = [
        Path(sys.executable).with_name("configmaker.py"),
        *runs,
        "-p",
        *projects,
        "--machine",
        "Synthetic",
        "--libprep-config",
        kit,
        "--libprep-sha256",
        digest,
    ]
    subprocess.run(command + (["--keep-batch"] if batch else []), check=True)
    config = yaml.safe_load(Path("config.yaml").read_bytes())
    assert config["organism"] == "homo_sapiens"
    assert "organism_inventory" not in config
    assert (
        config["libprep_selection"]["entry"].startswith("Custom ")
        and config["workflow"] == "default"
    )
    rows = project_format.read_project(config)
    expected = expected_sheet(batch, len(runs) > 1)
    assert list(rows) == list(config["samples"]) == [row[0] for row in expected[1:]]
    check_reads(config, runs, projects, batch, merged)
    subprocess.run(
        [args.bin / "snakemake", "--dry-run", "--cores", "1", "multiqc_report"], check=True
    )
    sheet = Path("data/tmp/sample_info.tsv")
    sheet.parent.mkdir(parents=True, exist_ok=True)
    project_format.write_samples(
        sheet, runpy.run_path(str(src / "scripts/create_sampleinfo.py"))["sample_info"](rows)
    )
    report = src / "misc/multiqc"
    dest = sheet.parent / "default/bfq"
    dest.mkdir(parents=True, exist_ok=True)
    output = dest / ".multiqc_config.yaml"
    subprocess.run(
        [
            args.bin / "python",
            report / "create_mqc_config.py",
            "--project-config",
            "config.yaml",
            "-S",
            sheet,
            "-p",
            projects[0],
            "--repo-dir",
            src,
            "--header-template",
            report / "mqc_header.txt",
            "--config-template",
            report / "multiqc_config-default.yaml",
            "-o",
            output,
        ],
        check=True,
    )
    mqc = yaml.safe_load(output.read_text())
    assert mqc["title"] == projects[0] and revision(src) in mqc["intro_text"]
    data = mqc["custom_data"]["general_statistics"]["data"]
    assert data.keys() == rows.keys()
    assert data["control_A" if batch else "control"]["Submitted_Dose"] == "<5"
    delivery = work / "delivery"
    afterFastq.post_workflow(projects[0], delivery, "default", analysis_dir=work)
    for path in (Path("samples.tsv"), sheet, delivery / f"{projects[0]}_samplesheet.tsv"):
        with path.open(encoding="utf-8", newline="") as stream:
            assert list(csv.reader(stream, delimiter="\t")) == expected, path
        assert path.read_bytes() == sheet.read_bytes()
    if len(runs) == 1:
        check_resume(work, runs[0], projects[0], config)
    print(f"PASS {work.name}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("tools", "workflows", "bin"):
        parser.add_argument("--" + arg, required=True, type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    for name in ("tools", "workflows", "bin"):
        setattr(args, name, getattr(args, name).absolute())
    for checkout in (args.tools, args.workflows):
        assert not subprocess.check_output(["git", "-C", checkout, "status", "--porcelain"])
        print(checkout.name, revision(checkout), flush=True)
    for name in ("project_format.py", "configmaker.py", "validation.py"):
        assert (Path(project_format.__file__).parent / name).read_bytes() == (
            args.tools / "configmaker" / name
        ).read_bytes()
    args.fixture = runpy.run_path(str(args.tools / "tests/format_one.py"))
    smtplib.SMTP = smtplib.SMTP_SSL = Mock(side_effect=AssertionError("SMTP disabled"))
    with tempfile.TemporaryDirectory(dir=Path(__file__).resolve().parents[1] / ".dev") as tmp:
        root = Path(tmp)
        (root / "sitecustomize.py").write_text(
            'import smtplib\nfrom unittest.mock import Mock\nsmtplib.SMTP=smtplib.SMTP_SSL=Mock(side_effect=AssertionError("SMTP disabled"))\n'
        )
        for key in list(os.environ):
            if key.startswith("GCF_"):
                del os.environ[key]
        os.environ.update(
            PYTHONPATH=str(root),
            PATH=str(args.bin) + os.pathsep + os.environ["PATH"],
            TMPDIR=str(root),
            XDG_CACHE_HOME=str(root / "cache"),
            MPLCONFIGDIR=str(root / "mpl"),
        )
        subprocess.run(
            [
                args.bin / "python",
                "-c",
                "import pathlib,sys,configmaker.project_format as p; assert pathlib.Path(p.__file__).read_bytes()==pathlib.Path(sys.argv[1]).read_bytes()",
                project_format.__file__,
            ],
            cwd=root,
            check=True,
        )
        for variant, paired, merged in (
            ("PE", True, False),
            ("SE", False, False),
            ("merged", True, True),
        ):
            runs = args.fixture["make_runs"](root / variant, paired=paired, merged=merged)
            for batch in (False, True):
                check_case(root / f"{variant}-batch-{batch}", runs, batch, merged, args)
            if variant == "PE":
                check_case(root / "owned", runs[:1], False, False, args)
        os.chdir(root.parent)


if __name__ == "__main__":
    main()
