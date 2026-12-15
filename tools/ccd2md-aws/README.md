# CCD2MD access from GitHub Actions

Use the AWS account hosting the existing thumbnail role. The GitHub OIDC provider must already exist. The template creates one named role and does not change the bucket or thumbnail role.

1. In CloudFormation in eu-north-1, create a stack with new resources. Upload ccd2md-role.json and name the stack MemProtMD-CCD2MD. Review the IAM changes, acknowledge named IAM resources and submit.
2. After CREATE_COMPLETE, check that the stack output RoleArn matches the GitHub Actions repository variable MEMPROTMD_CCD2MD_ROLE_ARN.
3. Once merged, run Check CCD2MD S3 access on main. A zero count is valid for an empty prefix. The session can only list that prefix. This does not verify writes.

Any workflow on main with id-token write can request the role. Protect main and review workflow changes. The role allows listing under ccd2md/, reading objects for verification and creating objects only with If-None-Match set to *. It grants no delete permissions. Future publishing jobs must use conditional PutObject, check returned sizes and SHA-256 checksums, and fail on existing keys. The probe does not transfer local files or publish results.
