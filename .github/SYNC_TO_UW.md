# Automatic pull requests into UW

The `Propose personal changes to UW` workflow runs on pushes to
`lmengel422/ichthyop:master`. It copies the pushed commits to
`uw-ssmc/ichthyop:sync/lmengel422-master` and opens one pull request into
`develop`. An existing open pull request receives subsequent pushes. After
merging, the next push with new commits opens a new pull request.

These repositories share Git history but are not in the same GitHub fork
network, so the UW review branch is needed. The workflow never force-pushes,
merges a pull request, or pushes directly to `develop`.

## One-time authentication

Create a fine-grained personal access token with:

- Resource owner: `uw-ssmc`.
- Repository access: only `ichthyop`.
- Repository permissions: Contents **read and write**, Pull requests **read
  and write**, and Workflows **read and write**. Workflows access is needed
  because the imported commits can change `.github/workflows`.
- An expiration appropriate for the UW organization's policy.

Complete UW SSO and any required organization approval for the token. In
`lmengel422/ichthyop`, go to **Settings > Secrets and variables > Actions**
and add a repository secret named **`UW_PR_TOKEN`** with the token value.
Keep the token in that secret only; never put it in chat or a repository file.
The workflow's built-in `GITHUB_TOKEN` cannot write to a different repository.

If UW prohibits this token type, a UW-approved GitHub App installation token
with the same repository permissions is needed instead. Do not substitute an
unapproved organization credential.

## Activation and review

Install `.github/workflows/sync-uw-pr.yml` on personal `master`, enable GitHub
Actions for the personal repository if necessary, and add the secret above.
Use **Actions > Propose personal changes to UW > Run workflow** for the first
run, or push a commit to `master`.

The initial comparison on 2026-12-04 found personal `master` 230 commits ahead
of UW `develop` (393 changed files). The initial PR includes that existing
history, not only later growth changes. Uncommitted local edits are excluded.

Review and merge the UW PR using **Create a merge commit**, preserving the
imported commit history. Squash or rebase merges can cause earlier commits to
appear in later synchronization PRs. Keep `sync/lmengel422-master` dedicated
to this workflow. If it is edited independently or personal `master` is
rewritten, the normal push fails instead of overwriting the branch. Inspect
the histories before repairing it.

The `UW_PR_TOKEN` owner needs permission to push the review branch and open
pull requests in UW. Organization branch rules and approval requirements
continue to apply. Rotate the secret before the token expires.
