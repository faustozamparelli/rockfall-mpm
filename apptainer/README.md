# TWINFALL on the cluster (Apptainer)

The image holds only the toolchain (gcc, cmake, zlib). The repository is
bind-mounted at `/workspace`; OpenBLAS and SuiteSparse (`external/install`) and
TWINFALL (`build-apptainer/`) are compiled from it, inside the container. A
change of the code needs no new image. Every script prints its options with `-h`.

## Once

```bash
git clone --recurse-submodules -b update-quadgrid-thrust git@github.com:twinfall-repo/mpm-repo.git
cd mpm-repo
source apptainer/build.sh                      # -> apptainer/twinfall.sif
./setup.sh 16 apptainer/twinfall.sif           # submodules (on the host) + OpenBLAS/SuiteSparse (in the container)
```

`setup.sh` runs `git submodule update --init --recursive` on the host, so a
clone without `--recurse-submodules` works too. After a `git pull` that moves a
submodule, run `git submodule update --init --recursive` again.

## Run

```bash
source apptainer/shell.sh -- ./run.sh kakouris_1          # here
apptainer/submit.sh -- ./run.sh kakouris_1 -- ./run.sh kakouris_2 -- ./run.sh Torrioni --transient
TWINFALL_MEM_GB=128 apptainer/submit.sh -- ./run.sh kakouris_1   # default: 2 ncpus, 64 GB, node shared
```

`submit.sh` first queues a build job (`./run.sh --build`), which compiles
TWINFALL once on a compute node, with `-march=native`. It then queues one job per
command, started only if the build succeeded. Those jobs do not compile
(`TWINFALL_SKIP_BUILD=1`), so they all run the same binary and never race in
the build folder. Logs are in `logs/`, results in `data/<case>/RUN_<timestamp>/`,
packed at the end of the job into `data/<case>/RUN_<timestamp>.tar.zst`; the mail
gives the `scp` command to download it (host: `hostname -f` of the login node,
or `TWINFALL_SCP_HOST`). Unpack with `tar -I zstd -xf RUN_<timestamp>.tar.zst`.

A run in the shell on the login node compiles there, for the CPU of the login
node: use another build folder (`TWINFALL_BUILD=build-login`) so that the jobs
never pick that binary up.

## Mail at the end of each job

Each job writes a summary, with the `scp` command for the archive, in
`~/.job_notify/`. The compute nodes cannot send mail, so a cron job on the
login node mails the new summaries. Set it up once per user, outside of the
repository (it serves all the projects that write to `~/.job_notify/`):

```bash
mkdir -p ~/bin && cp apptainer/notify.sh ~/bin/job_notify.sh && chmod +x ~/bin/job_notify.sh
crontab -e      # add: */5 * * * * PG_MAIL=name@example.org $HOME/bin/job_notify.sh
```

Test it without a job:

```bash
mkdir -p ~/.job_notify && printf '[test] subject\nbody\n' > ~/.job_notify/test.done
```

Within 5 minutes the mail arrives and `test.done` moves to `~/.job_notify/sent/`;
every mail sent is in `~/.job_notify/notify.log`. Nothing arrives: check that
`mail` exists on the login node (`command -v mail`) and `crontab -l`.

