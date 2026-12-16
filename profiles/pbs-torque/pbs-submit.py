#!/usr/bin/env python3
import os
import sys
import argparse
import subprocess

from snakemake.utils import read_job_properties

parser=argparse.ArgumentParser(add_help=False)
parser.add_argument("--depend", help="Space separated list of ids for jobs this job should depend on.")
parser.add_argument("-a", help="Declare the time when the job becomes eligible for execution.")
parser.add_argument("-A", help="Define the account string.")
parser.add_argument("-b", help="PBS Server timeout.")
parser.add_argument("-c", help="Checkpoint options.")
parser.add_argument("-C", help="Directive prefix in script file.")
parser.add_argument("-d", help="Working directory to be used (default: ~). PBS_O_INITDIR")
parser.add_argument("-D", help="Root directory to be used. PBS_O_ROOTDIR")
parser.add_argument("-e", help="standard error path.")
parser.add_argument("-f", help="Fault tolerant.",action="store_true")
parser.add_argument("-h", help="Apply user hold at submission time",action="store_true")
parser.add_argument("-j", help="Merge standard error and standard out. (oe or eo)")
parser.add_argument("-l", help="Resource list.")
parser.add_argument("-m", help="Mail options.")
parser.add_argument("-M", help="Mail users.")
parser.add_argument("-N", help="Name for the job.")
parser.add_argument("-o", help="standard output path.")
parser.add_argument("-p", help="Set job priority.")
parser.add_argument("-P", help="Proxy user for job.")
parser.add_argument("-q", help="Set destination queue.")
parser.add_argument("-t", help="Array request.")
parser.add_argument("-u", help="Set user name for job.")
parser.add_argument("-v", help="Environment variables to export to the job.")
parser.add_argument("-V", help="Export all environment variables.",action="store_true")
parser.add_argument("-w", help="Set working directory. PBS_O_WORKDIR")
parser.add_argument("-W", help="Additional attributes.")
parser.add_argument("--help", help="Display help message.",action="store_true")

parser.add_argument("positional",action="append",nargs="?")
args = parser.parse_args()

if args.help :
    parser.print_help()
    sys.exit(0)

jobscript = sys.argv[-1]

job_properties = read_job_properties(jobscript)

err_path = args.e
out_path = args.o

if "cluster" in job_properties:
    cluster = job_properties["cluster"]
    if "error" in cluster:
        err_dir = os.path.dirname(cluster["error"])
        if err_dir:
            os.makedirs(err_dir, exist_ok=True)
        err_path = cluster["error"]
    if "output" in cluster:
        out_dir = os.path.dirname(cluster["output"])
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)
        out_path = cluster["output"]

nodes = ""
ppn = ""
mem = ""
walltime = ""

if "threads" in job_properties:
    ppn = "ppn=" + str(job_properties["threads"])

if "resources" in job_properties:
    resources = job_properties["resources"]
    if "nodes" in resources:
        nodes = "nodes=" + str(resources["nodes"])
    if "mem" in resources:
        mem = "mem=" + str(resources["mem"])
    if "walltime" in resources:
        walltime = "walltime=" + str(resources["walltime"])

if ppn and not nodes:
    nodes = "nodes=1"

# Build argument list safely (no shell=True to avoid injection)
cmd_args = ["qsub"]
if args.a: cmd_args.extend(["-a", args.a])
if args.A: cmd_args.extend(["-A", args.A])
if args.b: cmd_args.extend(["-b", args.b])
if args.c: cmd_args.extend(["-c", args.c])
if args.C: cmd_args.extend(["-C", args.C])
if args.d: cmd_args.extend(["-d", args.d])
if args.D: cmd_args.extend(["-D", args.D])
if err_path: cmd_args.extend(["-e", err_path])
if args.f: cmd_args.append("-f")
if args.h: cmd_args.append("-h")
if args.j: cmd_args.extend(["-j", args.j])
if args.l: cmd_args.extend(["-l", args.l])
if args.m: cmd_args.extend(["-m", args.m])
if args.M: cmd_args.extend(["-M", args.M])
if args.N: cmd_args.extend(["-N", args.N])
if out_path: cmd_args.extend(["-o", out_path])
if args.p: cmd_args.extend(["-p", args.p])
if args.P: cmd_args.extend(["-P", args.P])
if args.q: cmd_args.extend(["-q", args.q])
if args.t: cmd_args.extend(["-t", args.t])
if args.u: cmd_args.extend(["-u", args.u])
if args.v: cmd_args.extend(["-v", args.v])
if args.V: cmd_args.append("-V")
if args.w: cmd_args.extend(["-w", args.w])

# Combine -W attributes (PBS qsub overrides earlier -W flags if repeated)
w_attrs = []
if args.W:
    w_attrs.append(args.W)
if args.depend:
    depend_ids = [m for m in args.depend.split() if m]
    if depend_ids:
        w_attrs.append("depend=afterok:" + ":".join(depend_ids))
if w_attrs:
    cmd_args.extend(["-W", ",".join(w_attrs)])

# Resource list from job properties (PBS syntax: nodes=N:ppn=P,mem=...,walltime=...)
res_list = []
if nodes and ppn:
    res_list.append(f"{nodes}:{ppn}")
elif nodes:
    res_list.append(nodes)
if mem:
    res_list.append(mem)
if walltime:
    res_list.append(walltime)
if res_list:
    cmd_args.extend(["-l", ",".join(res_list)])

# Extra positional arguments (excluding the trailing jobscript itself to avoid duplication)
if args.positional:
    extra_pos = [m for m in args.positional if m]
    if extra_pos and extra_pos[-1] == jobscript:
        extra_pos = extra_pos[:-1]
    cmd_args.extend(extra_pos)

# Append the jobscript once
cmd_args.append(jobscript)

res = subprocess.run(cmd_args, check=True, stdout=subprocess.PIPE)
print(res.stdout.decode().strip())
