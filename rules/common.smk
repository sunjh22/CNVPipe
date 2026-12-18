# =================================================================================================
#     Dependencies
# =================================================================================================

import pandas as pd
import os, sys, pwd, re
import socket, platform
import subprocess
from datetime import datetime

# Minimum Snakemake version for CNVPipe to run
snakemake.utils.min_version("5.7")

# CNVPipe Version (read from repository VERSION file)
_version_file = os.path.join(workflow.basedir, "VERSION")
cnvpipe_version = open(_version_file).read().strip() if os.path.isfile(_version_file) else "1.0.0"

# Validate config against schema
snakemake.utils.validate(config, schema="../schemas/config.schema.yaml")

# Store sample names into config['global']
if "global" in config:
    raise Exception("Config key 'global' cannot be defined in config file, please carefully check.")
else:
    config["global"] = {}

# Load sample table into a module-level variable (NOT stored in config to avoid
# JSON serialization issues with Snakemake >= 9.x when logging the config dict).
_samples_df = pd.read_csv(config["data"]["samples"], sep='\t', dtype=str).set_index(["sample"], drop=False)
snakemake.utils.validate(_samples_df, schema="../schemas/samples.schema.yaml")

# Reject duplicate sample names early (duplicate index breaks per-sample lookup & BAM paths).
if _samples_df["sample"].duplicated().any():
    dup_samples = sorted(_samples_df.loc[_samples_df["sample"].duplicated(), "sample"].unique())
    raise ValueError(
        "Duplicate sample names found in " + config["data"]["samples"] + ": "
        + ", ".join(dup_samples) + ". Each sample must have a unique name."
    )

# The name of control samples in sample tsv should start with 'control' keyword.
config["global"]["sample-names"] = list()
config["global"]["control-sample-names"] = list()
for s in _samples_df['sample']:
    if s.startswith('control'):
        config["global"]["control-sample-names"].append(s)
    else:
        config["global"]["sample-names"].append(s)

if not config["global"]["sample-names"]:
    raise ValueError(
        "No experiment (non-control) samples found in " + config["data"]["samples"] + ". "
        "At least one sample not prefixed with 'control' is required."
    )

config["global"]["all-sample-names"] = config["global"]["sample-names"] + config["global"]["control-sample-names"]

# Constrain the {sample} wildcard globally to actual sample names so Snakemake never
# confuses paired-end suffixes (_1/_2) with single-end rules or 'recurrent'/'recurrentCNVs'
# outputs with per-sample rules.
wildcard_constraints:
    sample = "|".join(re.escape(s) for s in config["global"]["all-sample-names"]),

def valid_filename(fn):
    # Only accept alnum, underscore, dash, and dot.
    return fn.replace('_', '').replace('-', '').replace('.', '').isalnum() and fn.isascii()

def valid_filepath(fn):
    # Only accept alnum, underscore, dash, dot, and slashes.
    clean = fn.replace('_', '').replace('-', '').replace('.', '').replace('/', '').replace('\\', '')
    return clean.isalnum() and clean.isascii()

# Always validate sample names (in both FASTQ and BAM input modes)
for index, row in _samples_df.iterrows():
    if not valid_filename(row['sample']):
        raise Exception("Invalid sample name: " + str(row["sample"]) +
            " - we only allow alpha-numerical, dots, dashes, and underscores.")

# Check whether fastq files exist and have valid paths when input is fastq
if not config['params'].get('bam-input', False):
    if 'fq1' not in _samples_df.columns:
        raise ValueError("Column 'fq1' is required in " + config["data"]["samples"] + " when bam-input is False.")
    problematic_filenames = 0
    for index, row in _samples_df.iterrows():
        fq1 = row['fq1']
        fq2 = row['fq2'] if 'fq2' in _samples_df.columns else float('nan')
        if pd.isnull(fq1) or not os.path.isfile(fq1) or (not pd.isnull(fq2) and not os.path.isfile(fq2)):
            raise Exception("Input fastq files listed in the input files table " + config["data"]["samples"] +
                " not found: " + str(fq1) + "; " + str(fq2))
        if not valid_filepath(fq1) or (not pd.isnull(fq2) and not valid_filepath(fq2)):
            problematic_filenames += 1

    # Warning about input names.
    if problematic_filenames > 0:
        logger.warning(
            "In " + str(problematic_filenames) + " of the " + str(len(config["global"]["all-sample-names"])) +
            " input fastq files listed in the input files table " + config["data"]["samples"] +
            " contain problematic characters. We generally advise to only use alpha-numeric" +
            " characters, dots, dashes, and underscores. "
        )
    del problematic_filenames

# Validate conditionally required resource paths early
_settings = config.get("settings", {})
if config['params'].get('single-cell', False):
    if not config['data'].get('bin-boundary'):
        raise ValueError("Config key 'data.bin-boundary' is required when params.single-cell is True.")
else:
    if config['params']['species'] == 'human' and not config['data'].get('delly-map'):
        raise ValueError("Config key 'data.delly-map' is required for human bulk CNV calling.")
    if _settings.get('gatk-snp', False) and config['params']['binSize'] < 4000:
        for _k in ('gatk-dbsnp', 'gatk-hapmap', 'gatk-omni', 'gatk-1000g'):
            if not config['data'].get(_k):
                raise ValueError(f"Config key 'data.{_k}' is required when settings.gatk-snp is True and binSize < 4000.")
if not config['params'].get('bam-input', False) and _settings.get('bqsr', False):
    for _k in ('gatk-dbsnp', 'gatk-mills', 'gatk-hg38'):
        if not config['data'].get(_k):
            raise ValueError(f"Config key 'data.{_k}' is required when settings.bqsr is True.")
del _settings

# Clean up the file name for the reference genome.
if config["data"]["genome"].endswith(".gz"):
    config["data"]["genome"] = os.path.splitext(config["data"]["genome"])[0]

# Store the path of CNVPipe as a variable
config['params']['absPath'] = workflow.basedir

# =================================================================================================
#     Pipeline User Output
# =================================================================================================

# Logger is learnt from Grenepipe: https://github.com/moiexpositoalonsolab/grenepipe.

# Get a nicely formatted username and hostname
username = pwd.getpwuid(os.getuid())[0]
hostname = socket.gethostname()
hostname = hostname + ("; " + platform.node() if platform.node() != socket.gethostname() else "")

# Get the conda version, if available.
try:
    process = subprocess.Popen(['conda', '--version'], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    out, err = process.communicate()
    out = out.decode('ascii')
    conda_ver = out[out.startswith("conda") and len("conda"):].strip()
    del process, out, err
    if not conda_ver:
        conda_ver = "n/a"
except Exception:
    conda_ver = "n/a"

# Get the conda env name, if available.
# See https://stackoverflow.com/a/42660674/4184258
conda_env = os.environ.get('CONDA_DEFAULT_ENV', 'n/a') + " (" + os.environ.get("CONDA_PREFIX", "n/a") + ")"
if conda_env == " ()":
    conda_env = "n/a"

# Get nicely wrapped command line
cmdline = sys.argv[0]
for i in range( 1, len(sys.argv)):
    if sys.argv[i].startswith("--"):
        cmdline += "\n                        " + sys.argv[i]
    elif sys.argv[i].startswith("-"):
        cmdline += "\n                        " + sys.argv[i]
    else:
        cmdline += " " + sys.argv[i]

# Get abs paths of all config files
cfgfiles = []
for cfg in workflow.configfiles:
    cfgfiles.append(os.path.abspath(cfg))
cfgfiles = "\n                        ".join(cfgfiles)

smpcnt = str(len(config['global']['sample-names']))
ctrsmpcnt = str(len(config['global']['control-sample-names']))

# Some helpful messages
logger.info("=====================================================================================")
logger.info(r"       ______  __   __ __        __ ______  ___   ______   _______ ")
logger.info(r"      /   ___\/  \ /  /\ \      / /|   _  \ \  \ |   _  \ /  ____/ ")
logger.info(r"     /   /    |   \|  | \ \    / / |  |_]  ||  | |  |_]  |  |___   ")
logger.info(r"    |   /     |       |  \ \  / /  |   ___/ |  | |   ___/|   ___|  ")
logger.info(r"     \  \_____|  |\   |   \ \/ /   |  |     |  | |  |    |  |____  ")
logger.info(r"      \______/|__| \__|    \__/    |__|     \__\ |__|    \_______\ ")
logger.info("")
logger.info("    Date:               " + datetime.now().strftime("%Y-%m-%d %H:%M:%S"))
logger.info("    User:               " + username)
logger.info("    Host:               " + hostname)
logger.info("    Conda:              " + str(conda_ver))
logger.info("    Python:             " + str(sys.version.split(' ')[0]))
logger.info("    Snakemake:          " + str(snakemake.__version__))
logger.info("    CNVPipe:            " + str(cnvpipe_version))
logger.info("    Conda env:          " + str(conda_env))
logger.info("    Command:            " + cmdline)
logger.info("")
logger.info("    Base directory:     " + workflow.basedir)
logger.info("    Working directory:  " + os.getcwd())
logger.info("    Config file(s):     " + cfgfiles)
logger.info("    Samples:            " + smpcnt)
logger.info("    ControlSamples:     " + ctrsmpcnt)
logger.info("")
logger.info("=====================================================================================")
logger.info("")

# No need to have these output vars available in the rest of the snakefiles
del username
del hostname
del conda_ver
del conda_env
del cmdline
del cfgfiles
del smpcnt
del ctrsmpcnt


# Helper function to get the name of the genome dictorary file as expected by GATK
def genome_dict():
    return os.path.splitext(config["data"]["genome"])[0] + ".dict"

# Helper function to get bam files and their index files
def get_sample_bam(samples):
    "Quickly access all sample bam file"
    bam = ["mapped/"+sample+".bam" for sample in samples]
    return bam

def get_sample_bai(samples):
    "Quickly access all sample bam index file"
    bai = ["mapped/"+sample+".bam.bai" for sample in samples]
    return bai
