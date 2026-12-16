"""HTCondor submission (lxbatch eossubmit): python -m experts.submit <stage> <cases> <strategies> <targets> <experts>.

Each list is comma-separated or "all" (settings.EXPERT_CASES; feature,cwola; X3872,PSI2S; nn,xgb,qsvm, or comb for the
combine stage); one job per combination. stage: tune, train, report, score or combine. The submit file and the logs go to
results/logs/<stage>/ (created before the submission: EOS paths only, as eossubmit needs). Each job runs in a scratch
directory on the worker (file transfer, nothing transferred back: every product is written to EOS by its absolute
path), where HTCondor also keeps the submitter's Kerberos credential cache, so the cache never lands on EOS."""
import itertools
import subprocess
import sys

from experts import common
from experts.common import settings

RESOURCES = {"tune": ("tomorrow", 8, 8), "train": ("tomorrow", 8, 8), "report": ("workday", 4, 8), "score": ("workday", 2, 8), "combine": ("workday", 4, 8)}
ALL = {"cases": settings.EXPERT_CASES, "strategies": ("feature", "cwola"), "targets": tuple(common.TARGETS), "experts": ("nn", "xgb", "qsvm")}


def main(stage, *lists):
    defaults = {**ALL, "experts": ("comb",) if stage == "combine" else ALL["experts"]}
    values = [defaults[key] if text == "all" else text.split(",") for key, text in zip(defaults, lists)]
    flavour, cpus, memory = RESOURCES[stage]
    logs = common.RESULTS / "logs" / stage
    logs.mkdir(parents=True, exist_ok=True)
    jobs = "\n".join(" ".join(item) for item in itertools.product(*values))
    sub = logs / "submit.sub"
    sub.write_text(f"""executable = {common.ML / "experts" / "job.sh"}
should_transfer_files = YES
when_to_transfer_output = ON_EXIT
transfer_output_files = ""
arguments = {stage} $(case) $(strategy) $(target) $(expert)
output = {logs}/$(case)_$(strategy)_$(target)_$(expert).$(ClusterId).out
error = {logs}/$(case)_$(strategy)_$(target)_$(expert).$(ClusterId).err
log = {logs}/condor.log
environment = "OMP_NUM_THREADS={cpus} ML_USE_XROOTD=1"
request_cpus = {cpus}
request_memory = {memory} GB
request_disk = 8 GB
requirements = (OpSysAndVer == "AlmaLinux9")
+JobFlavour = "{flavour}"
queue case, strategy, target, expert from (
{jobs}
)
""")
    subprocess.run(["bash", "-lc", f"module load lxbatch/eossubmit >/dev/null 2>&1; condor_submit {sub}"], check=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
