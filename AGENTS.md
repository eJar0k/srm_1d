# Agent development instructions — israel-shero/srm_1d_Ivans_vibes

## Governance and operating boundaries

The administrative provisions in this document and the linked governance guides implement the owner-approved [governance revision v0.1](docs/agent-tasks/GOVERNANCE_REVISION_V0_1.md). The original proposal is preserved as a historical review record. These provisions are limited to repository governance; they do not authorize technical activity, enlarge an existing claim, or waive any applicable safety, access, review, or execution requirement.

- **General orientation:** Read governance documents, issue metadata, repository inventory and workspace status; discuss administrative priorities and documentation needs. No task-specific technical audit, tests, implementation, repository mutations or claim manipulation. A blocked or suspended task does not prevent such administrative discussion.
- **Claimed task:** Existing requirements for scope, separate authorization, exclusive ownership, technical work and review continue to apply. Changing the conversational topic does not change ownership or scope.
- **Owner administration:** Explicitly authorized repository administration by the human maintainer. Agents must not exercise administrator bypass. Consequential changes require their own authorization and audit record.

If policies conflict, apply the stricter requirement and report the discrepancy. Neither a claim nor owner approval substitutes for independent review or other applicable requirements.

## Workspace preservation

Treat uncommitted files, untracked files and linked or nested worktrees as user-owned until their provenance and disposition are established. Distinguish local observations from remote records. For administrative inventory, record checkout path, branch or detached commit, worktree identity and dirty/untracked status. Report inaccessible state as unknown. Do not clean, reset, overwrite, remove worktrees, delete branches or force-push merely to tidy a checkout. Destructive cleanup requires separate explicit approval.

## Select and claim your own task

Choose the highest-priority eligible task in **this repository**, respecting live dependencies, claims, existing PRs and actual implemented code. If the user specifically assigns a task (for example INF-01), verify and prioritize that task rather than choosing a different one. Review live GitHub issues first; the more extensive docs/agent-task-queue branch may include unmerged planning material.

Read [agent self-assignment](docs/agent-tasks/AGENT_SELF_ASSIGNMENT.md), [supervised pilot policy](docs/agent-tasks/SUPERVISED_PILOT.md) and [claim protocol](docs/agent-tasks/CLAIM_PROTOCOL.md).

**You are responsible for claiming your task.** Using your own authorized **non-admin** GitHub credential with Actions: write, dispatch `claim-request.yml` yourself on `main` with task ID, agent ID, work branch and scope. Do not ask the human operator to press the Run workflow button. A dispatch is not a claim: verify completed success, the exact `claims/TASK-ID` ref and the matching published owner record before touching task code. If missing permissions, stop and report the one-time access needed.

For an eligible unclaimed task, implement only on `work/TASK-ID/AGENT-ID` (or the exact implementation branch recorded in your successful claim); test it and submit a scoped PR to `dev`. Preserve numerical correctness and compatibility. No task hopping, claim release or reassignment without a fresh authorized process.

**Do not bypass branch protection, approve your own PR to satisfy review, use administrator bypass, release/delete claims, or change GitHub rulesets.** After opening the PR, report evidence. An authorized independent integrator may merge only after the applicable checks, independent review and explicit owner approval for the specific PR. Agents must not merge their own PRs.

## Permanent branch policy

- `dev` is the primary development and integration branch. Start task branches from `dev` and target ordinary development pull requests to `dev`. Tested, scoped changes require independent review and explicit owner approval for each merge, subject to existing GitHub permissions, required checks, review rules and task-claim controls. The stricter approval requirement is retained pending a separate recorded policy decision. Never bypass protections or approve your own PR to satisfy required review.
- `main` is the stable milestone branch. Promote coherent, tested integration milestones from `dev` to `main` by a deliberate pull request; require explicit owner approval. Do not make routine development commits to `main`.
- Preserve both branches and their history. Do not force-push, delete either branch, or alter permissions or rulesets without explicit authorization. Existing trusted workflow dispatch refs are separate from development PR targets; do not change privileged workflow execution refs without a security review.
