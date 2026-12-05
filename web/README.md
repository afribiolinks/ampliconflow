# ampliconflow web

A web interface to the ampliconflow pipeline for people who do not use the
command line. Researchers open a page, choose their sequencing platform and
primers, drag in FASTQ files, mark controls and groups, and get a private link
to a results page with the HTML report and downloadable tables. Everything is
deleted automatically after 1–3 days.

```
browser ──HTTPS──► Caddy ──► ampweb (FastAPI, one process) ──► nextflow run … -profile docker
                              │  job queue (SQLite)               └─ task containers
                              └─ /srv/ampliconflow/data/jobs/<private-id>/{uploads,results,results.zip}
```

* **No accounts.** Each analysis has an unguessable 144-bit link; whoever has it
  can view or delete that analysis. An optional shared *access code* restricts
  who can start analyses (useful for a closed pilot).
* **Validation everywhere.** File names, FASTQ content, sample names, groups,
  primers and options are checked in the browser, again on the server, and again
  by the pipeline. Nothing typed by a user reaches a shell command.
* **Automatic deletion.** Unsubmitted uploads after 24 h; finished analyses after
  the retention period the user picked (max 3 days, configurable); failed or
  cancelled ones after 1 day. Intermediate files are deleted as soon as a run ends.
* **Restarts are safe.** Analyses running when the server stops are resumed
  (`nextflow -resume`) when it starts again.

## Try it on your own computer (demo mode, 5 minutes)

Needs Python ≥ 3.11, Java ≥ 17 and Nextflow ≥ 25.04 (see the pipeline README).
Demo mode runs the pipeline in stub mode: every step "runs" in seconds and
produces placeholder results, so you can click through the whole interface
without containers or databases.

```bash
cd ampliconflow/web
python3 -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt
cat > demo.toml <<'TOML'
data_dir = "./demo-data"
pipeline_dir = ".."
profile = "standard"
demo_mode = true
max_cpus = 2
max_memory = "4.GB"
TOML
AMPWEB_CONFIG=demo.toml python -m ampweb
```

Open http://127.0.0.1:8080, click **Start a new analysis**, then **Use example data**.

With Docker installed you can run *real* analyses locally the same way: set
`demo_mode = false` and `profile = "docker"`, and build the pipeline images
first (`make docker-build` in the pipeline folder). The example data comes with
its own small database, so it needs no downloads.

## Install on a server (Ubuntu 24.04)

A single virtual machine is enough for a team: 8–16 CPU cores, 32–64 GB RAM and
a few hundred GB of disk for uploads (they are deleted after a few days).

```bash
# 1. system packages: Java, Python, Docker, Caddy (HTTPS)
sudo apt-get update
sudo apt-get install -y openjdk-21-jre-headless python3-venv docker.io caddy git
sudo useradd --system --create-home --home-dir /srv/ampliconflow --groups docker ampweb

# 2. Nextflow
curl -fsSL -o nextflow https://github.com/nextflow-io/nextflow/releases/download/v25.04.6/nextflow-25.04.6-dist
sudo install -m 0755 nextflow /usr/local/bin/nextflow

# 3. the pipeline + the web app
sudo -u ampweb git clone <your repository> /srv/ampliconflow/pipeline
cd /srv/ampliconflow/pipeline
sudo -u ampweb make docker-build                      # builds the three pipeline images (~30 min)
sudo -u ampweb python3 -m venv /srv/ampliconflow/venv
sudo -u ampweb /srv/ampliconflow/venv/bin/pip install -r web/requirements.txt

# 4. reference databases (see assets/get_databases.sh) into /srv/ampliconflow/db/
sudo -u ampweb mkdir -p /srv/ampliconflow/db

# 5. settings, service, HTTPS
sudo -u ampweb cp web/ampweb.example.toml /srv/ampliconflow/ampweb.toml   # then edit it
sudo cp web/deploy/ampweb.service /etc/systemd/system/
sudo cp web/deploy/Caddyfile /etc/caddy/Caddyfile                       # set your domain
sudo systemctl daemon-reload
sudo systemctl enable --now ampweb
sudo systemctl reload caddy
```

Point a DNS name at the machine; Caddy obtains the HTTPS certificate
automatically. Check `journalctl -u ampweb -f` for the application log.

Before inviting users, run the example analysis once with `demo_mode = false`
to confirm the containers and databases work.

## Settings

All settings are in `ampweb.example.toml`, with comments. The ones you will
most likely change: `contact`, `access_code`, `max_concurrent_jobs`,
`max_cpus` / `max_memory`, the retention days, the upload limits, and the
`[[references]]` list (only entries whose file exists are offered to users).

## Operating it

* **Where is a user's analysis?** `/srv/ampliconflow/data/jobs/<id>/` — `run.log`
  (Nextflow output), `samplesheet.csv`, `params.json`, `results/`.
* **Disk full?** New analyses and uploads are refused below `min_free_disk_gb`.
  Expired analyses are removed every 5 minutes.
* **Updating:** `git pull` in `/srv/ampliconflow/pipeline`, rebuild the images if
  `containers/` or `conda/` changed, `sudo systemctl restart ampweb`. Running
  analyses resume after the restart.
* **Privacy statement:** the start page tells users their data is deleted after
  the retention period and that links are private. Adapt the wording in
  `ampweb/templates/index.html` and `help.html` to your institution's policy.

## Development

```bash
pip install -r requirements-dev.txt
python -m pytest -q tests
```

The code is small on purpose: `samples.py` (file pairing and validation →
pipeline inputs), `runner.py` (queue, progress, cleanup), `main.py` (HTTP),
`templates/` and `static/` (plain HTML, CSS and JavaScript; no build step).
