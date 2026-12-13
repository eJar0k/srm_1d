# Mandatory atomic task claim protocol

**Before any task-specific audit, implementation, tests, or code edits**, agents must **select and claim their own task** on GitHub. Reading the queue and checking task eligibility is permitted before claiming. The agent should initiate the claim workflow itself, without a separate human dispatch approval. See [self-assignment instructions](AGENT_SELF_ASSIGNMENT.md).

1. Fetch the live queue, issues, open PRs, and remote refs. A task is unavailable if it has an active claim, an open competing task PR, unresolved overlapping scope, or is completed/blocked. Historical closed PRs must be reviewed for dependencies and disposition; closure alone does not establish eligibility. Do not rely on a stale local checkout.
2. For task ID `<TASK_ID>`, **the agent dispatches** the trusted GitHub Actions `claim-request.yml` workflow itself on the designated default branch, supplying task, agent label, work branch and scope. The workflow creates the **fixed, exclusive** remote `claims/<TASK_ID>` ref using GitHub's create-only API; it fails if that ref already exists. Never force, reset, upsert or create agent-specific claim-ref alternatives. The shared name is the mutex.
3. A successful **workflow dispatch is not itself a claim**. Only after the workflow completes successfully and the exact claim ref and matching published ownership record are independently verified may the agent begin. If the workflow reports a definite conflict, choose the next eligible task. If the dispatch or create result is ambiguous, **stop and reconcile** before doing anything else. Do not retry blindly or assume the task belongs to this agent.
4. The trusted workflow **automatically publishes** the claim ownership notice: in SRM 1D to the designated issue #12 ledger; in openMotor to a commit comment on the verified base SHA. It records task, self-declared agent label, authenticated `github.actor`, workflow run, claimed ref, work branch, base SHA and scope. If publication fails, the claim remains locked and the agent **stops for reconciliation**. Do not begin work based on claim-ref existence alone.
5. Recheck the claim ref, **matching owner ledger entry**, and latest task/PR status **before starting work**. Create the normal implementation branch recorded in the ledger after the claim, not as the claim itself. Never work on the lock branch.
6. On completion, link the implementation PR and record `READY FOR REVIEW`. On abandonment, report `ABANDONED` and reason; **do not claim release unless an authorized coordinator has actually verified and released it**. **Do not delete the lock branch automatically**. A claim remains unavailable until separately approved reconciliation. A stale timestamp alone does not permit stealing a task. Agents must stop after PR submission until the supervised pilot owner approves a new work cycle.
7. Agents must never claim a task in the other repository on behalf of their current repository. Cross-repository dependencies require separate claims.

**Concurrency guarantee and limitation:** An exclusive remote ref creation can serialize competing agents even if they start seconds apart, provided the GitHub API truly uses create-only semantics. Comments, labels, and issue assignment are visible status signals, **not atomic locks**. The protocol prevents simultaneous task ownership; it does not by itself solve abandoned locks, offline work, or permissions failures. Coordinate recovery explicitly.

## Administrative lifecycle and reconciliation

The existing exclusive ref remains the lock. These administrative status labels do not change acquisition or verification, authorize technical activity, or permit automated state transitions.

| Status | Meaning | Lock |
|---|---|---|
| AVAILABLE | No active lock; other eligibility checks still apply | None |
| RESERVED | Acquisition independently verified | Retain |
| IN_PROGRESS | Holder reports authorized activity | Retain |
| BLOCKED | Unresolved blocker | Retain |
| SUSPENDED | Intentional pause | Retain |
| READY_FOR_REVIEW | Awaiting applicable review | Retain |
| ABANDONED | Holder reports work has ceased | Retain pending owner reconciliation |
| COMPLETED | Acceptance separately verified | Retain pending owner reconciliation |
| RELEASED | Owner verified actual release | None |

READY FOR REVIEW and READY_FOR_REVIEW are equivalent reporting labels. A topic change, suspension or status comment cannot transfer ownership, expand scope, authorize a second active task or release a lock. An open competing PR is a coordination blocker. A closed PR is historical evidence; its disposition and dependencies still require review. Partial submissions must disclose remaining acceptance criteria and must not be represented as completion.

Distinguish claim anchor, actual implementation base and PR review target in records. Report discrepancies; do not infer valid ownership from a mismatch.

Owner reconciliation records must preserve the original acquisition, authenticated actor, descriptive label, reference, commits, branch and PR history, reason for disposition, local/session state or its unknown status, owner authorization, and independent verification of the result. Retain the lock if cessation or ownership is unknown pending human risk review. Do not represent an authorized release as completed before verification. No automatic expiry, release, reassignment, takeover or fencing is introduced.
