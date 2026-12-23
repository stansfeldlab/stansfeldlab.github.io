# MemProtMD maintenance access: replacing and deleting objects

The publishing role (MemProtMDCCD2MDPublisher, `tools/ccd2md-aws/`) only creates objects. Nothing it writes can be
overwritten or deleted. This folder adds three narrower roles for the jobs that need more. Each role can be used only
from its own GitHub environment:

| Role | GitHub environment | May | Used by |
|---|---|---|---|
| MemProtMDSync | `memprotmd-sync` | read and **replace** the Oxford simulation files (`pdb/<id>/memprotmd/dppc/*`) and `pdb/<id>/input/<id>-ready.pdb` | `memprotmd-simfiles-sync.yml`, for simulations Oxford has rerun |
| MemProtMDAddDataset | `memprotmd-add-dataset` | read and **replace** an entry's `metadata.json` and its `ccd2md/physiological/*` or `ccd2md/dppc/*`, and add shared force fields | `memprotmd-systems-publish.yml` with "add": a physiological system for an entry published with DPPC only, or a DPPC system in place of one deleted with `memprotmd-delete.yml` |
| MemProtMDDelete | `memprotmd-delete` (a reviewer must approve each run) | list, read and **delete** current objects under `pdb/` and `ccd2md/` | `memprotmd-delete.yml` |

No role can delete an object version, or change versioning or the lifecycle rules. With versioning on, a replaced
or deleted object stays recoverable until the lifecycle rule below expires it.

## Setup (in this order)

1. **Turn on versioning.** In the S3 console, open the bucket memprotmd-data, then Properties, then Bucket Versioning,
   then Edit, then Enable. Versioning can later be suspended but not removed. `delete.py` refuses to run without it.
2. **Keep old versions for 30 days.** Open the bucket, then Management, then Create lifecycle rule:
   - name `keep-old-versions-30-days`, applied to all objects;
   - actions: "Permanently delete noncurrent versions of objects" after 30 days, and "Delete expired object delete
     markers or incomplete multipart uploads" (expired delete markers, and incomplete uploads after 7 days).

   Choose a longer period if you'd like more time to recover. Old versions are billed as storage while kept.
3. **Create the roles.** In CloudFormation in eu-north-1, create a stack with new resources from
   `maintain-roles.json`, named MemProtMD-Maintain. Acknowledge named IAM resources and submit. It uses the GitHub OIDC
   provider the other roles use.
4. **Create the GitHub environments** (Settings, then Environments):
   - `memprotmd-sync`: deployment branches limited to `main`, no reviewers. The sync runs unattended.
   - `memprotmd-delete`: deployment branches limited to `main`, required reviewer: you.
   - `memprotmd-add-dataset`: deployment branches limited to `main`, no reviewers (each publish run is started after review).
5. **Set the repository variables** (Settings, then Secrets and variables, then Actions, then Variables) from the
   stack outputs:
   - `MEMPROTMD_SYNC_ROLE_ARN` = SyncRoleArn. From the next run, the sync replaces the files of rerun simulations.
   - `MEMPROTMD_DELETE_ROLE_ARN` = DeleteRoleArn.
   - `MEMPROTMD_ADD_DATASET_ROLE_ARN` = AddDatasetRoleArn. Until it is set, publishing with "add" stops before uploading.

An existing MemProtMD-Maintain stack takes the AddDataset role by updating the stack with the new template
(CloudFormation, the stack, Update, Replace existing template, upload `maintain-roles.json`).

Until step 5, everything runs as before. The sync stays create-only, and the delete workflow can only plan.

## Deleting

Run **MemProtMD delete objects from S3** with:
- targets: keys, or prefixes ending in `/`, under `pdb/` or `ccd2md/`. Never the whole of either.
- optionally, a regular expression that keys must match;
- a reason.

It plans first: the summary lists every object, the total size and the plan's SHA-256. With dry run off, the delete job
waits for your approval in the environment. Read the plan, then approve or reject. Only objects unchanged since the
plan are deleted. Each deleted object is then checked to be gone, with its previous version still kept. Results are
kept as a run artifact for 400 days.

To recover a deleted object within the 30 days, delete its delete marker. In the console, turn on "Show versions", select
the delete marker, then Delete. Or use `aws s3api delete-object --bucket memprotmd-data --key KEY --version-id MARKER_ID`
with an administrator's credentials.
