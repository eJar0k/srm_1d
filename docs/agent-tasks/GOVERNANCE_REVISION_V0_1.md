# Repository governance revision — review draft

**Status:** Owner-approved direction; proposed policy text, not an effective repository rule.  
**Revision:** 0.1 — 2026-12-12 (America/Chicago date)  
**Scope:** Repository administration, access control, documentation, preservation and independent review only. No application code, scientific or engineering calculations, benchmark procedures, technical task execution, workflow code, or repository permissions are changed by this document.

## 1. Authority and precedence

The approved repository policy shall be consistent across the maintained branches and referenced governance documents. Until a revised policy is reviewed and adopted, existing controls remain in force and the more restrictive applicable requirement shall govern conflicts. Neither conversational approval nor a draft policy silently overrides branch protections, credential restrictions or claim verification.

The repository owner retains authority over access, claim release/reassignment, rulesets and protected-branch promotion. An agent shall not use owner bypass privileges or treat an administrator credential as its ordinary development identity. Independent review and the applicable explicit owner merge approval remain required pending formal resolution of the differing merge policies. This document does not authorize a merge or a change to the ruleset.

## 2. Operating modes (GOV-01)

| Mode | Permitted scope | Boundary |
|---|---|---|
| General orientation | Read governance documents, issue metadata, repository inventory and workspace status; discuss priorities and documentation needs | No task-specific technical audit, tests, implementation, repository mutations or claim manipulation |
| Claimed task | Only work that is independently authorized under applicable policies and verified task ownership | A claim is not an authorization to exceed scope or waive any review or safety requirement |
| Owner administration | Explicitly authorized governance and account administration by an authorized human maintainer | No delegation of administrative bypass to agents; retain records and separate approval for consequential changes |

Changing the topic of a conversation does not change the holder or scope of an existing claim. An agent may discuss unrelated administrative questions without representing that it has acquired another task. General orientation is not a loophole for task-specific technical work.

## 3. Branch policy and terminology (GOV-02)

Preserve the existing `dev` and `main` branch histories. Document the distinction between the ordinary integration branch and the stable branch consistently, without changing their protections or the trusted workflow execution reference. The current documents differ on whether each `dev` merge requires explicit owner approval; retain the stricter requirement until a separate, recorded policy decision resolves that conflict.

Use distinct terms in governance records:

- **Claim anchor:** the commit identified by the trusted acquisition workflow and recorded in the claim reference.
- **Implementation base:** the actual starting commit of a separately authorized work branch, if applicable.
- **Review target:** the branch targeted by a proposed pull request.

These fields are not interchangeable. A discrepancy shall be recorded and reviewed rather than concealed, and a policy draft does not validate an individual claim or branch.

An open competing PR, active claim or unresolved overlapping scope is a coordination concern. A closed PR is retained as history and is not by itself an active PR. Its contents, dependencies and disposition may still require review. A partial submission shall identify the outstanding acceptance criteria; it shall not mark the parent task complete without evidence and approval.

## 4. Claim lifecycle (GOV-03)

These are proposed administrative record labels, not an automated state machine. The existing exclusive reference remains the lock. Comments and issue labels do not acquire, release or transfer it.

| State | Meaning | Lock disposition |
|---|---|---|
| AVAILABLE | No active lock; other eligibility checks still apply | None |
| RESERVED | Acquisition independently verified | Retain |
| IN_PROGRESS | Holder reports authorized activity | Retain |
| BLOCKED | Holder reports an unresolved blocker | Retain |
| SUSPENDED | Holder intentionally pauses activity | Retain |
| READY_FOR_REVIEW | Submission awaiting applicable review | Retain |
| ABANDONED | Holder reports it has ceased work | Retain pending owner reconciliation |
| COMPLETED | Acceptance separately verified | Retain pending owner reconciliation |
| RELEASED | Authorized owner verified actual release | None |

No timeout, agent label, conversation change, branch existence, or comment alone establishes exclusive ownership or release. Unknown or contradictory status requires human review. An agent may report a status without claiming powers to perform its corresponding administrative transition. No automated expiry, takeover or reassignment is authorized.

## 5. Recovery record (GOV-04)

Owner-controlled recovery must preserve evidence and distinguish requested, approved and completed actions. Record:

- task and original acquisition record;
- authenticated dispatch actor and self-declared label, separately;
- reference and relevant commit identifiers;
- previous work branch and PR links;
- whether the session has ceased and local state has been inspected, or why that is unknown;
- reason for suspension, abandonment or other administrative disposition;
- owner approval, scope of the approval and verification of the resulting state.

If a session cannot be accounted for, preserve the lock pending explicit risk review. Preserve original records, logs and historical branches; do not edit old records to make history appear consistent. Never report a requested release as completed before independent verification. This draft does not authorize any existing claim release.

## 6. Workspace preservation (GOV-05)

Treat uncommitted changes, untracked files and linked or nested worktrees as user-owned until their provenance and disposition are established. Administrative inventory should distinguish local observations from remote state and include the checkout path, current branch or detached commit, linked-worktree identity, and whether dirty/untracked state exists.

Do not clean, reset, overwrite, force-push, remove worktrees or delete branches merely to obtain a tidy workspace. Where the local machine is inaccessible, record the state as unknown rather than inferring cleanliness from remote references. Separate any proposed destructive cleanup from ordinary inspection and obtain explicit authorization.

## 7. Identity and security review (GOV-06 / GOV-07)

A self-declared agent label is descriptive, not an authenticated principal. A shared authenticated application identity does not prove distinct session ownership. Maintain least-privilege access and independent review. Do not introduce unattended recovery, automated reassignments or unattended merges.

A later security review may use an unrelated synthetic repository with inert files to assess whether governance controls fail closed. The review should consider ambiguous acquisition outcomes, duplicated labels, missing records, conflicting status, owner-only operations, preservation of history, and conflicting policy documents. No tests against live development claims are authorized here. Mark each review item as not run, pass, fail or inconclusive, with evidence. This document makes no claim that identity separation or fencing has been implemented or validated.

## 8. Adoption and review checklist

- Compare the proposal with `AGENTS.md` on both branches, `CLAIM_PROTOCOL.md`, `AGENT_SELF_ASSIGNMENT.md`, and `SUPERVISED_PILOT.md`.
- Resolve any conflicting statements explicitly; preserve existing safeguards pending adoption.
- Have an independent authorized reviewer assess whether the final documentation is internally consistent and whether it creates unintended access or execution exemptions.
- Keep the proposed change documentation-only. Do not include application code, privileged workflow changes, technical task instructions, or changes to rulesets or live claims.
- Record the approved revision and effective date only after the applicable review and merge process.

## 9. Current case disposition

At the latest remote inspection in this conversation, task #37 had a new active claim, with ownership notice linked below. PR #41 was closed and unmerged, and the original work branch was preserved. The replacement local worktree and its uncommitted state were not independently verified. Preserve these records and leave the active claim unchanged; this document is not a release or reassignment authorization.

## Source records reviewed

- [AGENTS.md — main](https://github.com/israel-shero/srm_1d_Ivans_vibes/blob/main/AGENTS.md)
- [AGENTS.md — dev](https://github.com/israel-shero/srm_1d_Ivans_vibes/blob/dev/AGENTS.md)
- [CLAIM_PROTOCOL.md](https://github.com/israel-shero/srm_1d_Ivans_vibes/blob/main/docs/agent-tasks/CLAIM_PROTOCOL.md)
- [AGENT_SELF_ASSIGNMENT.md](https://github.com/israel-shero/srm_1d_Ivans_vibes/blob/main/docs/agent-tasks/AGENT_SELF_ASSIGNMENT.md)
- [SUPERVISED_PILOT.md](https://github.com/israel-shero/srm_1d_Ivans_vibes/blob/main/docs/agent-tasks/SUPERVISED_PILOT.md)
- [Previous owner release confirmation](https://github.com/israel-shero/srm_1d_Ivans_vibes/issues/12#issuecomment-7666671667)
- [New claim notice](https://github.com/israel-shero/srm_1d_Ivans_vibes/issues/12#issuecomment-7666696990)
- [Historical PR #41](https://github.com/israel-shero/srm_1d_Ivans_vibes/pull/41)

These branch links are mutable; the document records observations from the prior live inspection, not a new full repository or local-machine audit.
