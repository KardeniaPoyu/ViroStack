# Getting sequencing data onto the cluster

Read this when: the sequencing provider delivered data (Baidu Netdisk, FTP, a download link list,
cloud storage or a disk) and it has to reach the cluster, or an upload or download was interrupted.

You need: the delivery (or its links), the provider's checksum file (`md5.txt`, `MD5.txt`,
`*.md5`), the SSH alias of the cluster (`ssh hpc` works without a password), and the target
directory `PROJECT/raw/BATCH/`. Moving data needs the user's go-ahead.

## Rules

- One folder per delivery: `PROJECT/raw/BATCH/` (for example `raw/2026-11-majorbio/`). Keep file
  names, folder structure, the checksum file and the provider's sample sheet exactly as delivered.
- Every long transfer runs inside `tmux`, so a closed laptop or dropped SSH does not stop it.
- Use `rsync` (resumes), never plain `scp` (starts over).
- A transfer is finished only when the provider's checksums pass on the cluster.

## Baidu Netdisk (and other desktop-only deliveries)

1. The user downloads the folder with the Baidu Netdisk client to their computer (the client
   resumes by itself). Keep the folder as it is.
2. Upload from that computer (macOS or Linux; on Windows use WSL):

   ```bash
   tmux new -s upload
   rsync -avP --append-verify /path/to/delivery/ hpc:/data/study-a/raw/2026-11-majorbio/
   ```

   Leave with `Ctrl-b` then `d`; come back with `tmux attach -t upload`. If it stops, run the same
   `rsync` command again: it continues where it stopped. The trailing `/` copies the folder's contents.

## Links, FTP or provider tools on the cluster

Download directly on the cluster. Where to download is the user's choice and depends on the site, so
offer the options and let them pick; do not decide for them:

1. The login node, inside `tmux`. Simple, but some sites forbid or kill long downloads there.
2. A data-transfer node, if the site has one. Often the intended place for large downloads.
3. A submitted download job, if the site's compute nodes have internet (many do not; check first).
4. Your own machine, then `rsync` to the cluster (above), for small files or when the cluster
   cannot reach the provider.

Ask which the site allows. Example for options 1 and 2:

```bash
tmux new -s download
cd /data/study-a/raw/2026-11-provider
wget -c -i urls.txt        # a link list; -c resumes
```

For FTP folders `lftp -e "mirror -c REMOTE_DIR .; quit" ftp://HOST` resumes too. Cloud storage
deliveries (Aliyun OSS, Huawei OBS ...) use the provider's own tool and account, as the provider
describes; keep the same folder rule.

## Verify

```bash
cd /data/study-a/raw/2026-11-majorbio
md5sum -c md5.txt | tee md5-check.log
grep -v ': OK$' md5-check.log     # empty output means every file matched
```

If the checksum file lists paths that differ from the folder layout, run `md5sum -c` from the
folder those paths are relative to. A failed file is transferred again, not edited.

## Next

Turn the delivery into the sample table: [intake](intake.md). Do not rename files to make them fit;
the sample table points at them where they are.
