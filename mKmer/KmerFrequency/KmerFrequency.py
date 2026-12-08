'''
============================================================================
mKmer KmerFrequency - pipeline for choice of the best K value
============================================================================

Main function: 
    This module takes three histo-files as input, which are the output-file of the "jellyfish histo".And then 
    this pipeline can generates "KmerFrequency.png", which shows the distribution of K-mer for different 
    K values. In addition, the best K is automatically detected and written to "best_k.txt".

Auto-selection rule:
    The best K is the K whose histogram peak (the depth with the maximum
    frequency) is located at depth 1. If several K values satisfy this rule,
    the largest one is used (higher specificity). The detection result is
    printed and saved to "<output>/best_k.txt" (key=value lines, the first
    line is "best_k=<K>", so downstream steps can parse it automatically).

'''

description = '''
Method:

    pipeline for choice of the best K value:
        mKmer KmerFrequency --input [histo_file1] [histo_file2] [histo_file3] --output [output_folder]

    Note: The input must be three histo files.
          The best K is auto-selected (histogram peak located at depth 1, the
          largest qualifying K wins) and written to <output>/best_k.txt.
 
'''

import re
import os
import sys
import argparse
from shlex import quote
import subprocess as sp
import random
random.seed(42)

def read_histo(file_path):
    """Read a jellyfish histo file -> list of (depth, count) tuples."""
    records = []
    with open(file_path, 'r') as f:
        for line in f:
            parts = line.split()
            if len(parts) >= 2:
                try:
                    records.append((int(parts[0]), int(parts[1])))
                except ValueError:
                    continue
    return records

def extract_k(file_path):
    """Extract the K value from the histo file name (e.g. 13mer_counts.histo -> 13)."""
    match = re.search(r'(\d+)', os.path.basename(file_path))
    if match is None:
        raise ValueError("Cannot extract K value from histo file name: %s" % file_path)
    return int(match.group(1))

def select_best_k(histo_paths):
    """Select the best K.

    Rule: peak depth == 1. Among the qualifying K values the largest one is
    used. If no K qualifies, fall back to the smallest peak depth (largest K
    on ties) and say so in the returned reason string.

    Returns (best_k, best_histo_path, info_dict, reason).
    """
    info = {}
    candidates = []
    for path in histo_paths:
        k = extract_k(path)
        records = read_histo(path)
        if not records:
            raise ValueError("Empty or invalid histo file: %s" % path)
        peak_depth, peak_freq = max(records, key=lambda x: x[1])
        info[k] = {'path': path, 'peak_depth': peak_depth, 'peak_frequency': peak_freq}
        if peak_depth == 1:
            candidates.append(k)
    if candidates:
        best_k = max(candidates)
        reason = 'largest K whose histogram peak is at depth 1'
    else:
        min_peak = min(v['peak_depth'] for v in info.values())
        fallback = [k for k, v in info.items() if v['peak_depth'] == min_peak]
        best_k = max(fallback)
        reason = ('no K had its peak at depth 1; fell back to the smallest '
                  'peak depth (%d)' % min_peak)
    return best_k, info[best_k]['path'], info, reason

def write_best_k_file(output_dir, best_k, best_histo, reason):
    """Write the auto-selection result for downstream parsing (e.g. KmerAuto)."""
    best_k_file = os.path.join(output_dir, 'best_k.txt')
    with open(best_k_file, 'w') as f:
        f.write("best_k=%d\n" % best_k)
        f.write("best_histo=%s\n" % os.path.basename(best_histo))
        f.write("rule=%s\n" % reason)
    return best_k_file

def main(argv):
    if argv is None:
        argv = sys.argv
    parser = argparse.ArgumentParser(
                                    usage = globals()["__doc__"],
                                    description = description,
                                    formatter_class=argparse.RawTextHelpFormatter)
    
    group = parser.add_argument_group("KmerFrequency-specific options")
    group.add_argument('-i', '--input', type=str, nargs='+', help="list of histo files")
    group.add_argument('-o', '--output', type=str, help="output folder")
    args = parser.parse_args()

    histo_paths = args.input

    # ---- automatic best-K detection ----
    best_k, best_histo, info, reason = select_best_k(histo_paths)
    print("[KmerFrequency] Peak summary:")
    for k in sorted(info):
        v = info[k]
        status = " -> qualifies (peak at depth 1)" if v['peak_depth'] == 1 else ""
        print("  %d-mer: peak depth = %d, peak frequency = %d%s"
              % (k, v['peak_depth'], v['peak_frequency'], status))
    print("[KmerFrequency] Best K = %d (rule: %s)" % (best_k, reason))

    output_raw = args.output
    if not os.path.exists(output_raw):
        os.makedirs(output_raw)
    best_k_file = write_best_k_file(output_raw, best_k, best_histo, reason)
    print("[KmerFrequency] Best K written to %s" % best_k_file)

    input = ','.join(histo_paths)
    output = quote(output_raw) + '/'
    run_KmerFrequency_r(input, output)

def run_KmerFrequency_r(input, output):
    KmerFrequency_r_script = os.path.join(os.path.dirname(__file__), 'KmerFrequency.R')
    command = [
        'Rscript', KmerFrequency_r_script,
        '--input', input,
        '--out', output
    ]
    result = sp.run(command, capture_output=True, text=True)
    if result.returncode != 0:
        print(f"Error in KmerFrequency:\n{result.stderr}")
        raise RuntimeError("Command failed")

if __name__ == '__main__':
    sys.exit(main(sys.argv))
