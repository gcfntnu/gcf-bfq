# Working on BFQ

Start with [CONTRIBUTING.md](CONTRIBUTING.md), the executable
[development guide](docs/development.md), and the
[architecture and compatibility map](docs/development-architecture.md).
[README.md](README.md) is the operator and production-release reference.

## Task and checkout

- When planning the board or picking up an issue, identify which changes can stand
  alone on `bfq-dev` and which need each other to deliver one usable outcome.
  For coupled work, name the outcome in a tracking issue and target component
  PRs at its `delivery/<outcome>` branch. Clarify an unclear outcome before branching.
- Review the assembled delivery in one PR to current `bfq-dev`.
  Production promotion to `master` is a separate decision.
  See [Choosing a PR target](CONTRIBUTING.md#choosing-a-pr-target).
- Use a separate checkout or worktree for each independent task. Keep its
  environment, cache, generated configuration, state and outputs under that
  checkout's `.dev/` or an invocation-owned temporary directory. Never share a
  mutable working directory between independent agents.
- Read the issue, relevant source/tests and open overlapping work before editing.
  Record scope and affected shared interfaces in the issue or PR. Agree file
  ownership when collaborating; do not overwrite another contributor's work.
- A supplied checkout may already contain work. Inspect its branch, status and
  base before making changes; retain unrelated edits.

## Compatibility and scope

- Preserve current installed commands, input/output formats, configuration
  authority, state/legacy loading and restart behavior unless the issue explicitly
  changes them. `fm` is the same entry point as `flowcell-manager`, not a second CLI.
- Keep curated output-side inputs authoritative. Use the existing state store,
  execution leases and cleanup planning for lifecycle changes; never edit
  operational state JSON or delete outputs to make a test pass.
- Preserve FASTQs and their valid MD5 manifests on downstream reruns, prior
  successful analysis snapshots on failure, and processing completion when
  notification delivery fails.
- BFQ owns orchestration. Shared metadata/libprep rules belong to `gcf-tools`;
  scientific workflows and their tool-image configuration belong to
  `gcf-workflows`. Coordinate interface changes explicitly. Do not extend a BFQ
  issue into companion-repository implementation without task scope to do so.
- Update relevant documentation in the same PR as changed behavior. Keep changes
  bounded; do not bundle unrelated rewrites, formatting sweeps or dependency
  modernization.

## Verification and handoff

- Use `python3.11 scripts/dev.py setup`, then
  `python3.11 scripts/dev.py check fast`; run `check all` for the full local gate.
  Setup acquires dependencies; repeatable checks use the prepared environment.
  See the development guide for a deliberate local `gcf-tools` override.
- Tests must mock SMTP, including subprocesses. `BFQ_ENV=test` does **not**
  prohibit all mail. Never send real mail, start the processing daemon, touch
  production data/configuration or build/push/deploy images as a local check.
- Add meaningful regression coverage for changed behavior and exercise installed
  commands when CLI/packaging changes. Do not mistake mocked external processing
  for validation of scientific outputs or the deployed container.
- State the source/base revisions, changed behavior/interfaces, dependency
  baseline or override, checks and results, and limitations in the PR.
  Commit/push at logical checkpoints when authorized.
- Treat merging, production promotion, deployment and issue closure as separate
  decisions. Verify issue closure after an authorized merge.

The issue #143 regression is an explicit exception to the prohibition on local
workflow execution: `tests/test_resume_snakemake.py` runs only a tiny synthetic
text-file DAG in an invocation-owned directory. Do not extend it to scientific
workflows, production inputs, containers or real mail.

## Public repository content

Treat project-specific data and facility infrastructure details as non-public unless
explicitly approved for publication. This applies even when identifiers are pseudonymous,
contain no personal information, or cannot independently identify a person.

- Do not introduce real project, customer, sample, donor, pool, library or run identifiers;
  project-specific assignments or experimental designs; internal hostnames, addresses,
  storage paths, topology or deployment configuration into public repository content.
  This includes issues, comments, PR descriptions, commits, documentation, fixtures,
  logs, screenshots and uploaded artifacts.
- Describe the general behavior and use clearly synthetic examples. Preserve the
  relationships and edge cases needed to explain or reproduce the problem without
  copying real identifiers or unnecessary project details. Do not publish a mapping
  between synthetic and real identifiers.
- Reading information in a local file, user conversation, existing issue or repository
  history does not establish permission to republish it. Existing exposure is not
  permission to repeat it.
- Before committing or posting, review the complete content, including generated output
  and attachments, for project and infrastructure details. Replace unnecessary details
  with synthetic examples. If exact operational evidence is essential, keep it in an
  approved private location and publish only a general verification summary.
- Public software architecture, interfaces and documented path conventions may be
  described where needed. Distinguish these from facility-specific infrastructure and
  project-specific configurations.

## Server integration operations

Authors, reviewers and coordinating agents may recommend a server integration run.
Explain what it would establish. A human maintainer decides whether and when to
authorize the run and whether the merge should wait for its result.
Treat fixture checklists from earlier deliveries as options for the current PR.

Treat the server fixtures as a maintained integration-test harness: set up,
execute the requested profile and its acceptance checks, then report results.
Use the documented routine profile when no different scope is requested; do not
infer scope from unrelated development context. Development, exploratory
comparisons and follow-up fixes are separate operator-requested work, not steps
to add to a routine integration plan. A dry-run or outline request does not
authorize image builds, deployment or test execution.

For separately authorized server integration, build and push the BFQ test image
on the developer's local Docker engine. Never build on the test/production server
or use a remote Docker context as a fallback. Deploy through the site's single
canonical operator launcher, following the maintained private operations runbook.
Humans and agents use the same entry point; do not create per-issue or per-branch
server installations or ad hoc Docker launch commands.

Perform the remaining setup, fixture preparation/selection and lifecycle changes
inside that container using its maintained setup scripts, fixture helpers and
`fm` commands. Keep task evidence separate from the permanent operator directories;
reuse prepared inputs and reference/image caches, with mutable state/results in
the helper-managed sessions. Local source worktrees remain isolated. Keep actual
site paths, host details and operational evidence in the private operations repo.

Reuse the main shared operator window for routine launches instead of creating
one per image. Inspect its panes, container processes and execution leases
immediately before redeployment. If idle, proceed without further confirmation.
If work is running, check with an operator before stopping it, replacing the
container or repurposing the active pane. Use the fixed container name specified
by the private runbook; do not invent task-specific names.
