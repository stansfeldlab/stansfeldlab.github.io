# Allow GitHub Actions to publish MemProtMD thumbnails

In AWS IAM, open **Identity providers**. If the GitHub provider is absent, choose **Add provider → OpenID Connect**, enter `https://token.actions.githubusercontent.com` as the provider URL and `sts.amazonaws.com` as the audience.

Open **Roles → Create role → Custom trust policy** and paste the following, replacing `<AWS-ACCOUNT-ID>` with the bucket owner’s 12-digit AWS account ID:

```json
{
  "Version": "2012-10-17",
  "Statement": [{
    "Effect": "Allow",
    "Principal": {"Federated": "arn:aws:iam::<AWS-ACCOUNT-ID>:oidc-provider/token.actions.githubusercontent.com"},
    "Action": "sts:AssumeRoleWithWebIdentity",
    "Condition": {"StringEquals": {
      "token.actions.githubusercontent.com:aud": "sts.amazonaws.com",
      "token.actions.githubusercontent.com:sub": "repo:stansfeldlab/stansfeldlab.github.io:ref:refs/heads/main"
    }}
  }]
}
```

This uses the repository's default branch subject format. If the repository has opted into GitHub's immutable IDs, use `repo:stansfeldlab@354375914/stansfeldlab.github.io@1144330865:ref:refs/heads/main` for the subject.

Name the role **MemProtMDThumbnailPublisher**. In its **Permissions** tab, choose **Add permissions → Create inline policy → JSON**, paste the following and save as **WriteMolstarThumbnails**.

```json
{
  "Version": "2012-10-17",
  "Statement": [{
    "Effect": "Allow",
    "Action": "s3:PutObject",
    "Resource": "arn:aws:s3:::memprotmd-data/databases/PDB/thumbs/*.jpg"
  }, {
    "Effect": "Allow",
    "Action": "s3:ListBucket",
    "Resource": "arn:aws:s3:::memprotmd-data",
    "Condition": {"StringLike": {"s3:prefix": "databases/PDB/thumbs/*"}}
  }]
}
```

In the GitHub repository, open **Settings → Secrets and variables → Actions → Variables → New repository variable**. Set `MEMPROTMD_THUMBNAIL_ROLE_ARN` to the ARN copied from the role. The workflow obtains temporary credentials per run.

Once merged, choose **Actions → Render MemProtMD thumbnail → Run workflow**, select **main** and enter **7aky**. The job summary links to the JPEG after comparing its downloaded bytes with the render. The scheduled MemProtMD update queues new entry files after a successful push when the role variable is configured. For an existing or failed entry, run the same workflow with its Oxford simulation folder ID. The generated filename ends in `-molstar.jpg` to keep the current preview available for comparison.

To backfill missing thumbnails, choose **Actions → Backfill MemProtMD thumbnails → Run workflow** and set **confirm_all** to true. Update existing roles with the permissions above first. The workflow checks both `.jpg` and `-molstar.jpg` names, using both the short and `pdb_0000`-prefixed IDs where applicable. It renders once per entry only when a variant is missing, and never overwrites existing objects. It plans from the current MemProtMD index, processes up to 40 entries per job, and limits concurrency to 10 jobs. New entries continue to be queued by the scheduled update workflow.

[GitHub's AWS OIDC instructions](https://docs.github.com/en/actions/how-tos/secure-your-work/security-harden-deployments/oidc-in-aws)
