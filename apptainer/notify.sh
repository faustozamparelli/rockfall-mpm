#!/usr/bin/env bash
# Mail the summaries of the finished PBS jobs, the files ~/.job_notify/*.done written
# at the end of the jobs by apptainer/submit.sh of this and of the other projects:
# the first line is the subject, the rest is the body. Each summary is sent once and
# then moved to ~/.job_notify/sent/, and each mail is recorded in
# ~/.job_notify/notify.log.
#
# The compute nodes cannot send mail, so this runs from cron on the login node. It is
# shared by all the projects, so it is set up once, outside of the repositories:
#
#     mkdir -p ~/bin && cp apptainer/notify.sh ~/bin/job_notify.sh
#     crontab -e     # and add the line
#     */5 * * * * $HOME/bin/job_notify.sh
#
# The recipient is PG_MAIL, by default the user as for the mails of PBS, e.g.
#     */5 * * * * PG_MAIL=name@example.org $HOME/bin/job_notify.sh
# (PG_MAIL from pg_paper, where this script comes from: the same name keeps the
# crontabs already set up valid.)
#
# To test it without a job, after the cron line:
#     mkdir -p ~/.job_notify && printf '[test] subject\nbody\n' > ~/.job_notify/test.done
# within 5 minutes the mail arrives and test.done moves to ~/.job_notify/sent/.

set -euo pipefail

queue="${HOME}/.job_notify"
to="${PG_MAIL:-$(id -un)}"
mkdir -p "${queue}/sent"

shopt -s nullglob
for summary in "${queue}"/*.done; do
    tail -n +2 "${summary}" | mail -s "$(head -n 1 "${summary}")" "${to}"
    mv "${summary}" "${queue}/sent/"
    echo "$(date '+%F %T') sent $(basename "${summary}") to ${to}" >> "${queue}/notify.log"
done
