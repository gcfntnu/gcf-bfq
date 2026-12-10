# Contributing to BFQ

The goal is for a developer and their agent to complete a bounded issue through
local implementation and verification without another developer's chat history.
Operational integration, review and production promotion remain separate steps.

Use these references:

| Need | Reference |
| --- | --- |
| Install an isolated environment and run the checks | [Development guide](docs/development.md) |
| Find code responsibilities and compatibility boundaries | [Architecture map](docs/development-architecture.md) |
| Repository-specific agent instructions | [AGENTS.md](AGENTS.md) |
| Operate BFQ, choose restart boundaries, build or promote production | [README](README.md) |
| Understand the BFQ 2 operational baseline | [BFQ 2](docs/bfq2.md) |

## Choosing a PR target

**If every follow-up were postponed, could we support the state this change
leaves on `bfq-dev`?** A self-contained fix or compatible
improvement can branch from and target current `bfq-dev`. Give a known upstream
regression priority for a verified fix or revert.

When planning the board, look for issues that depend on each other. Issues in
the same workflow can have independent PRs. For a shared delivery, agree on
the outcome and PR targets before implementation.

1. Use one tracking issue (an existing issue is fine). Name the outcome, who will
   verify it, the contributing issues and companion PRs, and what an operator
   should be able to observe. If the outcome is unclear, agree on it before implementation.
2. Create a short-lived `delivery/<outcome>` branch from current `bfq-dev`. Base
   each component branch on it and target it with the component PR. Keep reviews small,
   bring in upstream changes regularly, and exercise the first complete path early.
3. Open one PR in this repository from the delivery branch to `bfq-dev` and
   link any companion PRs in their own repositories. Bring the candidate up to date
   with upstream, review the combined diff, and run the applicable checks.
   Record the revisions tested, any companion merge order, and acceptance results.
   A known regression in a supported path blocks upstream merge. Production
   promotion is a later decision.

For example, restoring `fm`'s ability to read an existing state file can land on
its own. If a new analysis restart option needs coordinated changes to the
manager preview, cleanup plan and execution, stage those pieces together.
An operator must be able to trust that the preview describes what the restart
will rebuild and which FASTQs and valid MD5 manifests it will preserve.

## Start a bounded task

Read the issue and identify its intended behavior, relevant source/tests and
compatibility constraints. Check existing PRs for overlapping files or interfaces.
Record ownership, the chosen PR target and any dependency on another task in the issue or PR.

Create the issue branch from its chosen target in an isolated worktree.
Set `pr_target` to the shared delivery branch for a component PR.

```bash
git fetch origin
pr_target=bfq-dev  # For a component, use delivery/<outcome> here.
git worktree add -b issues/NUMBER-short-description ../bfq-NUMBER "origin/$pr_target"
cd ../bfq-NUMBER
python3.11 scripts/dev.py setup
python3.11 scripts/dev.py check fast
```

Replace `NUMBER` and `short-description` with the task's actual values. Separate
clones work equally well. Confirm `git status --short` and `git rev-parse HEAD`
before editing an existing workspace. Do not reset or clean another task's work.

The supported local loop is documented in [development.md](docs/development.md).
It uses a checkout-owned `.dev/` directory. Activation, shell startup changes,
global Python installs, instrument mounts, Docker and `/opt` setup are not part
of that loop. Authentication for cloning/pushing is personal setup: use your
normal Git credentials or the available GitHub connector. Do not commit tokens,
credentials, internal operational configuration or customer data. The workflow
does not require a particular coding agent, hosted session or personal skill.

## Work concurrently

Each independent task gets its own branch, checkout/worktree, `.dev/` and test
paths. Git objects may be shared by worktrees; mutable environments, configuration,
state, outputs and caches may not be shared between tasks. Use `tmp_path` or a
uniquely owned invocation directory for tests. Avoid hard-coded paths even when
they happen to be unused on one developer's machine.

Check especially for overlap in `state.py`, stage orchestration, CLI entry points,
configuration selection, dependency declarations and fixture helpers. If two
tasks need the same interface, agree its contract and implementation order in
the issues/PRs. Rebase or merge the completed prerequisite deliberately, then
repeat the affected checks. Do not silently take over another contributor's file
or rely on an unrecorded chat decision. Setup copies an explicit local
`gcf-tools` override and builds its wheel; checks use that snapshot, not a live
editable companion checkout. Use a dedicated companion checkout for concurrent
coordinated work, rerun setup after its edits and report its revision/dirty state.

A simple rehearsal is two independent worktrees at the same commit, each running
the documented setup and checks. Each should report its own `.dev/` paths and
source/dependency identity, without writing in the other's tree. This verifies
development isolation; it does not authorize two production daemons to share
operational state or scratch space.

## Implement and verify

Preserve the [compatibility contracts](docs/development-architecture.md#compatibility-contracts)
unless the issue explicitly changes them. Prefer small changes with observable
benefits. Reuse BFQ's lifecycle, validation and notification mechanisms instead of
introducing parallel paths. A shared-domain change may need a coordinated
`gcf-tools` issue; a scientific workflow change belongs to `gcf-workflows`.

Run focused existing tests while implementing; add regression coverage where it
proves changed behavior. Use the common check command before handoff:

```bash
python3.11 scripts/dev.py check fast
python3.11 scripts/dev.py check all
```

`fast` covers the existing automated suite, lint/format checks and installed
editable-command smoke checks. `all` additionally runs the compact operational
scenarios and checks the built wheel in a separate environment. Run
`python3.11 scripts/dev.py check scenarios` for the operational profile alone.
The [development guide](docs/development.md) defines the exact profiles,
dependency preparation and diagnostics. Keep lint and formatting
checks non-mutating; make intentional formatting edits as normal source changes.

Tests must not send real email. Use mocked SMTP and the development harness's
subprocess protection; setting `BFQ_ENV=test` alone is insufficient. Local checks
must not run real demultiplexers, Snakemake workflows or containers, or change
production mounts, configuration or state. Do not run bare `bfq` as a smoke test:
it starts the processing service. Installed `bfq --version` and manager help/version
checks are safe entry points exercised by the harness.

Existing tests named `*_integration.py` exercise multiple BFQ components using
temporary files and doubles at external boundaries. They are part of the local
suite, not proof of a server integration pass. The
[operational scenario guide](docs/operational-scenarios.md) describes the
dedicated installed-command/recovery profile, its deterministic synthetic data,
retained artifacts, and external boundaries.

If a claim needs real execution, say what the available checks leave open.
Authors, reviewers and coordinating agents may recommend a server run in the issue
or PR. Identify the question and the result that would answer it. A human maintainer
decides whether and when to authorize the run and whether the merge should wait.
Use the [server integration instructions](AGENTS.md#server-integration-operations)
and relevant fixture guides to carry out an authorized run.

## PR and handoff

Commit at logical checkpoints and push the issue branch so work survives a local
session. Open the feature PR against its chosen target, explaining the operational
problem and resulting behavior first. A short handoff should include:

- Issue(s), intended outcome, starting base commit and current source commit.
- Compatibility constraints, affected files/interfaces and decisions relevant to
  concurrent work.
- Dependency baseline or explicit override; exact check commands and results.
- Known limitations, unresolved questions, and any server checks recommended or
  requested. Distinguish observed failures from checks that have yet to run.

Update documentation in the same PR as behavior it describes. Reference the
tracking issue and component issue in PRs to a delivery branch. Use `Closes #NUMBER`
in the PR to `bfq-dev` for each issue it actually completes. After the upstream
merge, verify that the linked issues closed. If a completed
issue remains open, close it deliberately with the implementing PR and validation
evidence once authorized.

Feature review precedes upstream merge. Promotion from
`bfq-dev` to **`master`** is a separate deliberate PR, using a regular merge to
preserve the shared history. Follow the existing [production policy](README.md#versions-and-production-updates)
for image tags and builds; a successful local check does not merge, promote,
deploy or send notifications. No new release scheme or per-PR release manifest
is required.

The issue #143 regression is an explicit exception to the prohibition on local
workflow execution: `tests/test_resume_snakemake.py` runs only a tiny synthetic
text-file DAG in an invocation-owned directory. Do not extend it to scientific
workflows, production inputs, containers or real mail.
