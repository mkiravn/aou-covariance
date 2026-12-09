#!/usr/bin/env python3
"""Run aucov_across_pops stage notebooks on Google Batch (dsub), one job per (run, notebook).

  python scripts/dsub_stage.py smoke                    # once: image check
  python scripts/dsub_stage.py submit --runs yri lwk --nbs kin_pheno_cov pheno_cov_ibd --report
  python scripts/dsub_stage.py status [--tag TAG]
  python scripts/dsub_stage.py pull --runs yri lwk      # mirror -> ~/aucov_runs/<run>

Each job pulls the stage's inputs from the run's params.mirror, runs
`python -m aoucov --run R nb NB --force`, and pushes the stage dir, report/<NB>/
and notebooks/<NB>.ipynb back to the mirror. --report adds report_greml_across_pops,
which waits in its own job until every other job of the submission has finished.
"""

from __future__ import annotations

import argparse
import datetime
import json
import math
import os
import re
import subprocess
import sys
import tempfile

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
from aoucov import load_run  # noqa: E402
from aoucov.manifest import target_items  # noqa: E402

REPORT_NB, REPORT_RUN = "report_greml_across_pops", "chb_chs"
READS = {   # stages each notebook reads (optional ones skipped when absent)
    "kin_pheno_cov": ["grm_shards", "phenotypes", "pcrelate", "weir_goudet"],
    "pheno_cov_ibd": ["grm_shards", "phenotypes", "pcrelate", "weir_goudet", "ilash"],
    "greml": ["grm_shards", "phenotypes", "pcrelate", "weir_goudet", "ilash"],
    "geo_cov": ["grm_shards", "pcrelate", "weir_goudet"],
}
SHARED = {"geo_cov": ["zip3_table"]}   # run inputs copied from <mirror>/../shared/<dir> (zip3_pull uploads them)
IMAGE = "gcr.io/deeplearning-platform-release/base-cpu"
TAG_FILE = os.path.expanduser("~/.aoucov_dsub_last_tag")


def sh(*a, check=True):
    return subprocess.run(list(a), check=check, capture_output=True, text=True).stdout


def mirror(cfg, local=""):
    m = cfg.params.get("mirror")
    if not m:
        raise SystemExit(f"run {cfg.run_id} has no params.mirror")
    return m.rstrip("/") + ("/" + local.strip("/") if local else "")


def rel(cfg, uri):
    assert uri.startswith(cfg.root), uri
    return uri[len(cfg.root):].strip("/")


def home_path(cfg, r):   # the run root as the job sees it: its HOME, the repo at ~/repo
    home, root = os.path.expanduser("~"), cfg.root
    base = "~/repo/" + os.path.relpath(root, REPO) if root.startswith(REPO + "/") else "~" + root[len(home):]
    return base + ("/" + r if r else "")


def stage_dir(cfg, st):
    return rel(cfg, os.path.dirname(target_items(cfg, st)[0][0]))


def n_people(cfg):
    ids = target_items(cfg, "grm_shards")[0][0].split(".grm.bin.")[0] + ".grm.id"
    try:
        return len(sh("gcloud", "storage", "cat", mirror(cfg, rel(cfg, ids))).splitlines())
    except subprocess.CalledProcessError:
        return 10000


def highmem(gb, min_cpu=2):
    cpu = next(c for c in (2, 4, 8, 16, 32, 64) if c >= min_cpu and 6.5 * c >= gb)
    return f"n1-highmem-{cpu}"


def machine(nb, n):
    pairs = n * (n - 1) / 2
    if nb in ("kin_pheno_cov", "pheno_cov_ibd", "geo_cov"):   # ~6 float32 pair arrays + int64 indices + float64 temporaries
        return highmem(1.5 * 200 * pairs / 1e9 + 4)
    if nb == "greml":   # ~16 dense n x n float64 at once; BLAS-bound, so cores too
        return highmem(1.5 * 16 * 8 * n * n / 1e9 + 4, min_cpu=16 if n > 5000 else 4)
    return "n1-standard-4"


def job_env(cfg, nb, reads):
    pull = []
    for st in reads:
        if st in cfg.stages and not cfg.stages[st].dir.startswith("gs://"):
            d = stage_dir(cfg, st)
            pull.append(f"{mirror(cfg, d)}|{home_path(cfg, d)}")
    for k in SHARED.get(nb, []):
        d = os.path.dirname(os.path.expanduser(cfg.input(k)))
        pull.append(f"{mirror(cfg).rsplit('/', 1)[0]}/shared/{os.path.basename(d)}|~{d[len(os.path.expanduser('~')):]}")
    push = [f"{home_path(cfg, d)}|{mirror(cfg, d)}"
            for d in sorted({f"report/{nb}", f"report/{nb.removeprefix('report_')}"})]
    if nb in cfg.stages:
        d = stage_dir(cfg, nb)
        push.insert(0, f"{home_path(cfg, d)}|{mirror(cfg, d)}")
    return pull, push


def unmet_in_mirror(cfg, needs):
    import dataclasses
    from aoucov.manifest import stage_status
    from aoucov.store import GcsStore
    import glob
    roots = {}   # every run's local root -> its mirror, for stages that live in another run ({parent_root})
    for f in glob.glob(os.path.join(os.environ.get("AOUCOV_RUNS") or os.path.join(REPO, "runs"), "*.json")):
        c = load_run(f)
        if c.params.get("mirror") and not c.root.startswith("gs://"):
            roots[os.path.expanduser(c.root)] = mirror(c)
    params = {k: roots.get(os.path.expanduser(v).rstrip("/"), v) if isinstance(v, str) else v
              for k, v in cfg.params.items()}
    m = dataclasses.replace(cfg, root=mirror(cfg), params=params)
    out = {}
    for st in needs:
        miss = stage_status(m, st, store=GcsStore()).missing
        if miss:
            out[st] = f"{len(miss)} missing, e.g. {miss[0]}"
    return out


def patch_dsub(tag):
    import dsub
    p = os.path.join(os.path.dirname(dsub.__file__), "providers", "google_utils.py")
    s = open(p).read()
    s2 = re.sub(r"cloud-sdk:(\d+\.\d+\.\d+-)?slim", f"cloud-sdk:{tag}", s)
    if s2 != s:
        open(p, "w").write(s2)
    for root, _, files in os.walk(os.path.dirname(dsub.__file__)):
        for f in files:
            if f.endswith(".pyc"):
                os.remove(os.path.join(root, f))
    assert f"cloud-sdk:{tag}" in open(p).read(), "dsub wrapper image patch did not apply"
    assert "gcloud storage cp" in s2, "dsub < 0.5.3 (uses gsutil); pip install 'dsub>=0.5.4'"


def dsub_base(D, sa):
    return ["dsub", "--provider", "google-batch", "--project", D["project"], "--regions", D["region"],
            "--service-account", sa, "--network", f"projects/{D['project']}/global/networks/network",
            "--subnetwork", f"projects/{D['project']}/regions/{D['region']}/subnetworks/subnetwork",
            "--use-private-address"]


def service_account(D):
    return D.get("service_account") or sh(
        "curl", "-s", "-H", "Metadata-Flavor: Google",
        "http://metadata.google.internal/computeMetadata/v1/instance/service-accounts/default/email").strip()


def submit(a):
    head = REPORT_RUN if a.report and not a.runs else a.runs[0]
    D = load_run(head).params["dsub"]
    tag = a.tag or datetime.datetime.now().strftime("s%Y%m%d-%H%M%S")
    prefix = f"{D['logging'].rstrip('/')}/stage/{tag}"
    sha = sh("git", "-C", REPO, "rev-parse", "HEAD").strip()
    if sh("git", "-C", REPO, "status", "--porcelain", "--untracked-files=no").strip():
        print("warning: uncommitted changes are NOT in the job (it runs HEAD)", file=sys.stderr)

    jobs = [(r, nb) for r in a.runs for nb in a.nbs]
    if a.report:
        jobs.append((REPORT_RUN, REPORT_NB))
    plan = []
    for r, nb in jobs:
        cfg = load_run(r)
        if nb == REPORT_NB:
            pull = []
            for rr in a.report_runs:
                c = load_run(rr)
                pull += job_env(c, nb, ["greml", "kin_pheno_cov"])[0]
            push = job_env(cfg, nb, [])[1]
            waits = " ".join(f"{x}.{y}" for x, y in jobs if y != REPORT_NB)
            n = 0
        else:
            needs = list(cfg.stages[nb].needs) if nb in cfg.stages else []
            pull, push = job_env(cfg, nb, list(dict.fromkeys(needs + READS.get(nb, []))))
            if not a.no_check:
                unmet = unmet_in_mirror(cfg, needs)
                if unmet:
                    raise SystemExit(f"{r}/{nb}: not complete in {mirror(cfg)}: {unmet}\n"
                                     f"  sync first: python -m aoucov --run {r} sync")
            waits = ""
            n = n_people(cfg) if not a.dry_run else 10000
        mt = a.machine or machine(nb, n)
        plan.append(dict(run=r, nb=nb, machine=mt, n=n, pull=pull, push=push, wait=waits,
                         nb_local=home_path(cfg, f"notebooks/{nb}.ipynb"), nb_gs=mirror(cfg, f"notebooks/{nb}.ipynb")))

    print(f"tag {tag}  code {sha[:8]}  logs {prefix}/logs")
    for p in plan:
        print(f"  {p['run']:<12} {p['nb']:<26} {p['machine']:<16} n={p['n']:<6} pulls {len(p['pull'])}"
              + (f"  waits for {len(p['wait'].split())} jobs" if p["wait"] else ""))
    if a.dry_run:
        for p in plan:
            print(json.dumps(p, indent=1))
        return 0

    tgz = os.path.join(tempfile.mkdtemp(), "code.tgz")
    sh("git", "-C", REPO, "archive", "--format=tar.gz", "-o", tgz, "HEAD")
    sh("gcloud", "storage", "cp", tgz, f"{prefix}/code.tgz")
    bin_gs = ""
    gcta = os.path.expanduser(load_run(head).params.get("tools", {}).get("gcta", ""))
    if any(p["nb"] == "greml" for p in plan) and gcta and os.path.exists(gcta):
        bin_gs = f"{prefix}/bin"
        sh("gcloud", "storage", "cp", gcta, f"{bin_gs}/{os.path.basename(gcta)}")
    patch_dsub(D["cloud_sdk_tag"])
    sa = service_account(D)
    for p in plan:
        cmd = dsub_base(D, sa) + [
            "--logging", f"{prefix}/logs/", "--image", a.image, "--name", f"{p['nb'][:20]}-{p['run'][:12]}",
            "--label", f"tag={tag}", "--label", f"run={p['run']}", "--label", f"nb={p['nb']}",
            "--machine-type", p["machine"], "--disk-size", str(a.disk),
            "--env", f"RUN={p['run']}", "--env", f"NB={p['nb']}", "--env", f"CODE_GS={prefix}/code.tgz",
            "--env", f"STATUS_GS={prefix}/status", "--env", f"PULL={' '.join(p['pull'])}",
            "--env", f"PUSH={' '.join(p['push'])}", "--env", f"WAIT_FOR={p['wait']}",
            "--env", f"WAIT_HOURS={a.wait_hours}", "--env", f"BIN_GS={bin_gs if p['nb'] == 'greml' else ''}",
            "--env", f"AOUCOV_GIT_SHA={sha}",
            "--env", f"NB_LOCAL={p['nb_local']}", "--env", f"NB_GS={p['nb_gs']}",
            "--script", os.path.join(REPO, "scripts", "dsub_stage_job.sh")]
        out = subprocess.run(cmd, capture_output=True, text=True)
        if out.returncode:
            print(out.stderr, file=sys.stderr)
            return out.returncode
        print(f"  submitted {p['run']}/{p['nb']}: {out.stdout.strip()}")
    with open(TAG_FILE, "w") as fh:
        fh.write(f"{tag} {head}\n")
    print(f"\ncheck: python scripts/dsub_stage.py status   (tag {tag})")
    return 0


def smoke(a):
    D = load_run(a.run).params["dsub"]
    patch_dsub(D["cloud_sdk_tag"])
    test = f"{D['logging'].rstrip('/')}/stage/smoke"
    cmd = dsub_base(D, service_account(D)) + [
        "--logging", f"{test}/logs/", "--image", a.image, "--name", "stage-smoke", "--machine-type", "n1-standard-2",
        "--command", "set -e; gcloud --version | head -1; python3 -c 'import numpy, pandas, scipy, matplotlib, nbclient, "
                     "nbformat, ipykernel; print(\"python ok\", pandas.__version__)'; "
                     f"echo ok | gcloud storage cp - {test}/ok.txt", "--wait"]
    rc = subprocess.run(cmd).returncode
    print("smoke", "passed" if rc == 0 else f"FAILED; gcloud storage cat {test}/logs/*.log")
    return rc


def last_tag():
    try:
        return open(TAG_FILE).read().split()
    except FileNotFoundError:
        raise SystemExit("no submission recorded; pass --tag and --runs")


def status(a):
    tag, head = (a.tag, a.runs[0] if a.runs else REPORT_RUN) if a.tag else last_tag()
    D = load_run(head).params["dsub"]
    out = sh("dstat", "--provider", "google-batch", "--project", D["project"], "--location", D["region"],
             "--users", "*", "--status", "*", "--label", f"tag={tag}", "--full", "--format", "json")
    rows = json.loads(out or "[]")
    prefix = f"{D['logging'].rstrip('/')}/stage/{tag}"
    marks = set(os.path.basename(u) for u in sh("gcloud", "storage", "ls", f"{prefix}/status/", check=False).split())
    groups = {"queued": [], "running": [], "done": [], "failed": []}
    for j in rows:
        lab = j.get("labels", {})
        name, st = f"{lab.get('run')}/{lab.get('nb')}", j.get("status")
        if st == "SUCCESS":
            groups["done"].append(name)
        elif st in ("FAILURE", "CANCELED"):
            groups["failed"].append(name)
        elif f"{lab.get('run')}.{lab.get('nb')}.running" in marks:
            groups["running"].append(name)
        else:
            groups["queued"].append(name)
    print(f"{tag}: " + "  ".join(f"{k} {len(v)}" for k, v in groups.items())
          + "".join(f"  | {k}: {' '.join(sorted(v))}" for k, v in groups.items() if v and k != "done"))
    if groups["failed"]:
        print(f"logs: gcloud storage ls {prefix}/logs/")
    return 0


def pull(a):
    for r in a.runs:
        cfg = load_run(r)
        root = os.path.expanduser(cfg.root)
        for d in a.dirs:
            src, dst = mirror(cfg, d), f"{root}/{d}"
            os.makedirs(dst, exist_ok=True)
            print(f"{src} -> {dst}")
            subprocess.run(["gcloud", "storage", "rsync", "-r", src, dst])
    return 0


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("submit")
    s.add_argument("--runs", nargs="*", default=[])
    s.add_argument("--nbs", nargs="*", default=[])
    s.add_argument("--report", action="store_true", help=f"also {REPORT_NB}, after the rest")
    s.add_argument("--report-runs", nargs="*", default=["chb_chs", "yri", "lwk", "stu_itu_beb", "pjl",
                                                         "asw_10k", "even_10k", "uniform_10k", "ceu_gbr_10k"])
    s.add_argument("--machine", help="override the per-stage machine type")
    s.add_argument("--disk", type=int, default=100)
    s.add_argument("--image", default=IMAGE)
    s.add_argument("--wait-hours", type=int, default=36)
    s.add_argument("--tag")
    s.add_argument("--dry-run", action="store_true")
    s.add_argument("--no-check", action="store_true", help="skip the check that needed stages are complete in the mirror")
    t = sub.add_parser("status")
    t.add_argument("--tag")
    t.add_argument("--runs", nargs="*", default=[])
    k = sub.add_parser("smoke", help="one tiny job: does the image have gcloud and the python stack?")
    k.add_argument("--run", default=REPORT_RUN)
    k.add_argument("--image", default=IMAGE)
    u = sub.add_parser("pull")
    u.add_argument("--runs", nargs="+", required=True)
    u.add_argument("--dirs", nargs="+", default=["kin_pheno_cov", "pheno_cov_ibd", "greml", "geo_cov", "report", "notebooks"])
    a = p.parse_args()
    return {"submit": submit, "status": status, "pull": pull, "smoke": smoke}[a.cmd](a)


if __name__ == "__main__":
    raise SystemExit(main())
