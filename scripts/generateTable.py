#!/usr/bin/env python3
"""Generate the samples table (samples.tsv) for CNVPipe from a directory of FASTQ files.
Usage: python generateTable.py <directory-with-fastq-files> [<samples.tsv>]"""

import sys, os
import re
from collections import namedtuple
try:
    from termcolor import colored
except ImportError:
    def colored(text, *_args, **_kwargs):
        return text

# Valid extensions for fastq files that we are looking for.
extensions = [ ".fastq", ".fa", ".fq", ".fastq.gz", ".fa.gz", ".fq.gz" ]

# If no output file name is given as second command line argument, use this one.
outfile = "samples.tsv"

# =================================================================================================
#     Functions
# =================================================================================================

# We want nicer data access than just addressing matches by tuple indices.
# We store the file names of the two matches, as well as the position where the match of the '1'/'2'
# char match occurrs. While finding match candidates, we also need the indices in the input list.
Match = namedtuple("Match", ['seq1', 'seq2', 'pos', 'idx1', 'idx2'])

def get_fastq_files(indir):
    # Get all files in the given directory that match our file extensions, and sort them,
    # so that adjacent entries are potential paired files.
    seqfiles = []
    for dirpath, subdirs, filenames in os.walk(indir):
        # print(filenames)
        for f in filenames:
            path = os.path.abspath(os.path.join(dirpath, f))
            if path.endswith( tuple( extensions )):
                seqfiles.append(path)
    seqfiles.sort()
    return seqfiles

def match_pe_files(s1, s2):
    # Split into dir and file name. If the dirs already differ, we are done.
    # We are doing this check so that we can rely on having the same dir below.
    # We also add the trailing slash to the dir, so that we have the full path length correctly.
    s1s = os.path.split(s1)
    s2s = os.path.split(s2)
    if s1s[0] != s2s[0] or len(s1s[1]) != len(s2s[1]):
        return -1;
    dirn = str(s1s[0])
    if not dirn.endswith('/'):
        dirn += '/'

    # Find the single position at which the two file basenames differ,
    # or -1 if they differ in more than one position
    # (or are the same string, but that should not happen in our case).
    pos = -1
    for i, (c1, c2) in enumerate(zip(s1s[1], s2s[1])):
        if c1 != c2:
            if pos != -1:
                return -1
            else:
                pos = len(dirn) + i

    # In case that they do _not_ differ in exactly one position, we are done.
    if pos == -1:
        return -1

    # Now check whether that position is `1` and `2` respectively,
    # for forward and backward strand, and return the result.
    # Any value > -1 means, yes, those are forward and backward strand.
    # As our strings come in sorted, we only need to check one permutation.
    if s1[pos] == '1' and s2[pos] == '2':
        return pos
    else:
        return -1

def mate_confidence(match):
    # Not every single character difference between two file names is a mate indicator:
    # `control1_1.fq.gz` and `control2_1.fq.gz` also differ in exactly one place, but that
    # digit belongs to the sample name, not to the read pair. A real mate indicator (a `1`
    # or `2`, optionally preceded by an `R`) is written right after an `R`, right after a
    # separator, or at the very start of the file name, so we use the character in front of
    # the difference to tell these cases apart. Higher values mean more trustworthy.
    if match.pos <= 0:
        # The difference is the first character, which cannot have an `R` in front of it.
        return 0
    c = match.seq1[ match.pos - 1 ]
    if c == 'R' or c == 'r':
        return 2
    if c == '_' or c == '-' or c == '.':
        return 1
    return 0

def get_mates(seqfiles):
    # Walk through that list and find pairs of reads by checking for single character differences,
    # where one of the file names is `R1`, and the other is `R2`.
    # print(seqfiles)
    mates = []
    while len(seqfiles):
        seq1 = seqfiles.pop(0)
        # print(seq)
        candidates = []
        for j in range(len(seqfiles)):
            seq2 = seqfiles[j]
            match_pos = match_pe_files(seq1, seq2)
            if match_pos > -1:
                # print(seq1, seqfiles[j])
                # We found a candidate. Add it, as well as the index of the second match file.
                match = Match(seq1=seq1, seq2=seq2, pos=match_pos, idx1=0, idx2=j)
                candidates.append(match)
        if len(candidates) == 0:
            # Did not find any matches. Single end read.
            match = Match(seq1=seq1, seq2="", pos=-1, idx1=0, idx2=None)
            mates.append(match)
        elif len(candidates) == 1:
            # Found one match, which we now use. Add to results,
            # and remove the second match file from the inputs.
            mates.append(candidates[0])
            seqfiles.pop(candidates[0].idx2)
        else:
            # Found multiple matches. We pick the candidate whose difference looks most like a
            # mate indicator, and, among equally convincing ones, the one whose difference sits
            # closest to the end of the file name, where mate indicators usually are.
            # If none of the candidates has such an indicator, we fail, as in that case, we
            # cannot determine the right match from the file naming scheme.
            cand_idx = max(
                range(len(candidates)),
                key = lambda i: (mate_confidence(candidates[i]), candidates[i].pos)
            )
            best_conf = mate_confidence(candidates[cand_idx])
            if best_conf == 0:
                # Here, no candidate has an indication of which one is the mate. We fail.
                print(colored("Found multiple conflicting match pair candidates.", "red"))
                print("File " + seq1 + " matches with:")
                for cand in candidates:
                    print("  -  " + cand.seq2)
                print(
                    "We cannot automatically determine match pairs with this. Please consider "
                    "renaming your files so that the intended match pairs have the letter 'R' "
                    "in front of the two numbers, like 'R1' and 'R2'."
                )
                sys.exit(1)
            if best_conf < 2:
                # The pair we picked is plausible, but not clearly marked as a read pair,
                # so we ask the user to double check this particular one.
                print(colored(
                    "File " + seq1 + " matches more than one other file. We picked " +
                    candidates[cand_idx].seq2 + ", as its difference is the one closest to " +
                    "the end of the file name, where mate numbers usually are. Please check " +
                    "that this pair is correct.", "yellow"
                ))
            # Here, we have determined a pair that works. Add it to the results, and remove
            # the second sequence from the inputs.
            mates.append(candidates[cand_idx])
            seqfiles.pop(candidates[cand_idx].idx2)

    return mates

def control_sample_name(name):
    # CNVPipe tells experiment and control samples apart by the `control-` prefix of the
    # sample name (see `rules/common.smk`), but control FASTQ files are rarely named that way:
    # common naming schemes are `control1_1.fq.gz`, `Control_1.fq.gz`, or `control-A_1.fq.gz`.
    # We thus rewrite every name that starts with `control` into the form CNVPipe expects,
    # so that the user does not have to rename their FASTQ files beforehand.
    # Names that do not start with `control` are returned unchanged.
    m = re.match(r'control[._-]*(?P<rest>.*)', name, flags=re.IGNORECASE)
    if m is None:
        return name
    # Strip a redundant separator (as in `control-A`), and use the bare name as unit number
    # if the file is called just `control` (as in `control_1.fq.gz`), so that we always end
    # up with the `control-` prefix that CNVPipe requires.
    rest = m.group('rest').strip('._- ')
    return 'control-' + rest if rest else 'control-1'

def get_sample_name(match):
    # Expects one element of the get_mates function output list,
    # and cleans up the beginning and end of the file names to get a clean sample name.
    if match.pos >= 0:
        # If the char immediately before the 1/2 is an R, we clean this.
        # Then, we also clean trailing dashes, dots, and underscores.
        # We do not do this in one step, as that might truncate sample names ending in 'r'.
        name = re.split( '/', match.seq1[:match.pos] )[-1]
        if name[-1:] == 'R' or name[-1:] == 'r':
            name = name[:-1]
        name = name.rstrip( '-_.' )
    else:
        # Remove directory, and try to find the extension to remove
        # (which should always succeed, as we only picked those files in the first place).
        n = re.split( '/', match.seq1 )[-1]
        name = n
        for s in extensions:
            if n.endswith(s):
                name = n[:-len(s)]
                break
    return control_sample_name( name )

# Helper to check if a file path contains weird characters.
def valid_filepath( fn ):
    # Only accept alnum, underscore, dash, dot, and slashes.
    clean = fn.replace('_', '').replace('-', '').replace('.', '').replace('/', '').replace('\\', '')
    return clean.isalnum() and clean.isascii()

def write_table(mates, outfile):
    # If the same sample name occurs, make this different units (1..n) of that sample name.
    samplenames = {}
    mate_cnt = 0
    invalid_samples = 0
    invalid_files = 0
    with open( outfile, 'w' ) as out:
        # Write the table header. We currently also write the `platform` column, but as do not know
        # what the platform is, we just provide a dummy '-' here. Users can then edit this as needed.
        # We could make this an argument of the script, but let's keep it simple for now.
        out.write("sample\tfq1\tfq2\n")
        for match in mates:

            # Get the name and unit for the sample.
            # If samples with the same name appear, we give them increasing unit numbers.
            name = get_sample_name( match )
            if name not in samplenames.keys():
                samplenames[name] = 1
            else:
                samplenames[name] += 1
            unit = samplenames[name]

            # If this is a mate pair, print its two files. If it is single, print the file.
            if match.pos >= 0:
                # Print the matches, with the difference in red, so that the user
                # can check that the pairing is correct.
                match_pos = match.pos
                print()
                print(colored("Match (paired end):", "green"))
                print(
                    match.seq1[0:match_pos] +
                    colored(match.seq1[match_pos], "red") +
                    match.seq1[match_pos+1:]
                )
                print(
                    match.seq2[0:match_pos] +
                    colored(match.seq2[match_pos], "red") +
                    match.seq2[match_pos+1:]
                )
            else:
                print()
                print(colored("No match (single end):", "yellow"))
                print(match.seq1)
            print(colored("Name: " + name + ", unit: " + str(unit), "blue"))

            # Now print the result table.
            out.write(name + "\t" + match.seq1 + "\t" + match.seq2 + "\n")
            if match.pos >= 0:
                mate_cnt += 1

            # Count the still invalid names. Can only happen without --clean
            if not valid_filepath( name ):
                invalid_samples += 1
            if not valid_filepath( match.seq1 ):
                invalid_files += 1
            if len(match.seq2) > 0 and not valid_filepath( match.seq2 ):
                invalid_files += 1

    # Summary for the user
    print()
    print("Summary:")
    print(colored("Found " + str(mate_cnt) + " mates.", "green"))
    print(colored("Found " + str(len(mates) - mate_cnt) + " singles.", "yellow"))

    # Warn about duplicate sample names (CNVPipe requires unique sample names)
    dup_names = [k for k, v in samplenames.items() if v > 1]
    if dup_names:
        print(colored(
            "Warning: duplicate sample names detected (" + ", ".join(sorted(dup_names)) + "). "
            "CNVPipe requires unique sample names in samples.tsv; please review and rename "
            "duplicate entries before running the pipeline.", "yellow"
        ))

    # Warn about invalid file names
    if invalid_samples > 0:
        print(colored(
            "Out of these, " + str(invalid_samples) + " sample names contain invalid characters. "
            "This might cause trouble when using CNVPipe with these files. "
            "Please use only alpha-numeric characters, dots, dashes, and underscores.", "red"
        ))
    if invalid_files > 0:
        print(colored(
            "Out of these, " + str(invalid_files) + " fastq files contain invalid characters. "
            "This might cause trouble when using CNVPipe with these files. "
            "Please use only alpha-numeric characters, dots, dashes, and underscores.", "red"
        ))

def yes_or_no(question):
    while True:
        reply = str(input(question+' (y/n): ')).lower().strip()
        if len(reply):
            if reply[0] == 'y':
                return True
            if reply[0] == 'n':
                return False

# =================================================================================================
#     Main function that actually does stuff
# =================================================================================================

if __name__ == "__main__":
    # Need at least input dir, and maybe output file name as command line args.
    if len(sys.argv) < 2 or len(sys.argv) > 3:
        sys.exit("Need directory path as input, and optionally output file name")
    indir = sys.argv[1]
    if len(sys.argv) == 3:
        outfile = sys.argv[2]

    # Output file check.
    if os.path.exists(outfile):
        if not yes_or_no("Output file `" + outfile + "` exists. Do you want to overwrite?"):
            sys.exit()

    print("We will now process the directory and look for paired end mates.")
    print("Please use the provided output to check that the mates are correctly assigned to each other,")
    print("and that the extracted sample names make sense!")
    print("(If not, this script here has to be adapted accordingly.)")

    # Get the read mate pairs and write them to a table.
    seqfiles = get_fastq_files( indir )
    mates = get_mates( seqfiles )
    write_table( mates, outfile )
