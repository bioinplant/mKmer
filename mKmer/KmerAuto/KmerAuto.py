'''
============================================================================
mKmer KmerAuto - end-to-end pipeline from raw fastq to cell-by-kmer matrix
============================================================================

Main function:
    This module chains the whole upstream part of the mKmer pipeline with a
    single command:

        [1] umi_tools whitelist + extract
                                : build a cell-barcode whitelist (optional,
                                  --cell-number) and move barcode/UMI into
                                  the read name
        [2] RemoveDuplicates    : deduplicate reads by barcode+UMI identifier
        [3] smAnnotation        : kraken2 + bracken species annotation
        [4] jellyfish           : k-mer counting for each candidate K
        [5] KmerFrequency       : auto-select the best K (histogram peak at
                                  depth 1, largest qualifying K wins)
        [6] KmerRank            : knee-point x value = recommended number of
                                  high count K-mers (topkmer)
        [7] jellyfish dump      : kmer_counts_dumps.fa for the best K
        [8] KmerCell            : cell-by-kmer matrix (kmer_matrix.rds)

    Downstream (Seurat clustering -> marker K-mers -> KmerGOn / KmerGOp) is
    kept as separate commands because it needs interactive parameter tuning.

'''

description = '''
Method:

    one-command pipeline from raw fastq to the cell-by-kmer matrix:
        mKmer KmerAuto --fastq1 [raw_R1.fq.gz] --fastq2 [raw_R2.fq.gz] \\
                       --bc-pattern [umi_tools_bc_pattern] \\
                       --klist 11,12,13 \\
                       --db [kraken2_database_directory] \\
                       --output [out_folder]

    Input already extracted (skip umi_tools):
        mKmer KmerAuto --fastq2 R2_extracted.fq.gz --skip-umi \\
                       --klist 11,12,13 --db [kraken2_db] --output [out_folder]

    Skip species annotation (no kraken2 database needed):
        add --skip-annotation

    Optional overrides:
        --bestK <K>       force the best K (skip KmerFrequency selection)
        --topkmer <N>     force the number of high count K-mers (skip KmerRank)
        --no-plot         skip the KmerFrequency.png plot
        --threads <N>     threads for jellyfish (default 4)
        --jf-hash-size S  jellyfish hash size (default 100M)
        --cell-number N   build a umi_tools whitelist of N high-quality cells
                          and filter by it (see umi_tools.sh for the example)
        --umi-extra "..." extra options passed to umi_tools extract

    Note: --bc-pattern follows the umi_tools pattern syntax, e.g.
          "CCCCCCCCCCCCCCCCCCCCCCCCCCCCNNNNNNNN" (20bp cell barcode + 8bp UMI)
          so that the read name ends with "<barcode>_<umi>", which matches the
          29-character rule used by RemoveDuplicates.

'''

import os
import sys
import argparse
import shlex
import shutil
import subprocess as sp
import random
random.seed(42)

# Make sibling modules importable both when installed and when run from source
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from mKmer.KmerFrequency.KmerFrequency import extract_k, select_best_k, write_best_k_file

PKG_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # .../mKmer
KMERFREQUENCY_SCRIPT = os.path.join(PKG_DIR, 'KmerFrequency', 'KmerFrequency.py')
KMERRANK_SCRIPT = os.path.join(PKG_DIR, 'KmerRank', 'KmerRank.py')
KMERCELL_SCRIPT = os.path.join(PKG_DIR, 'KmerCell', 'KmerCell.py')
REMOVEDUPLICATES_SCRIPT = os.path.join(PKG_DIR, 'RemoveDuplicates', 'RemoveDuplicates.py')
SMANNOTATION_SCRIPT = os.path.join(PKG_DIR, 'smAnnotation', 'smAnnotation.py')
DEFAULT_K2RTOOL = os.path.join(PKG_DIR, 'smAnnotation', 'kraken2-report', 'kraken2-report')


def banner(message):
    print("\n" + "=" * 76 + "\n[KmerAuto] %s\n" % message + "=" * 76)


def run_tool(cmd_list, tag, stdout_file=None):
    """Run an external tool; optionally redirect stdout to a file."""
    if stdout_file is not None:
        with open(stdout_file, 'w') as out:
            result = sp.run(cmd_list, stdout=out, stderr=sp.PIPE, text=True)
    else:
        result = sp.run(cmd_list, capture_output=True, text=True)
        if result.stdout:
            print(result.stdout, end='')
    if result.returncode != 0:
        print(f"Error in {tag}:\n{result.stderr}")
        raise RuntimeError(f"{tag} failed")
    return result


def run_python_script(script_path, script_args, tag):
    command = ['python', script_path] + script_args
    result = sp.run(command, capture_output=True, text=True)
    if result.stdout:
        print(result.stdout, end='')
    if result.returncode != 0:
        print(f"Error in {tag}:\n{result.stderr}")
        raise RuntimeError(f"{tag} failed")


def read_key_value_file(file_path):
    """Parse 'key=value' lines -> dict."""
    result = {}
    with open(file_path, 'r') as f:
        for line in f:
            line = line.strip()
            if '=' in line:
                key, value = line.split('=', 1)
                result[key.strip()] = value.strip()
    return result


def read_first_number(file_path):
    with open(file_path, 'r') as f:
        for line in f:
            line = line.strip()
            if line:
                return int(float(line))
    raise ValueError("No number found in %s" % file_path)


def find_histo_for_k(histo_paths, k):
    for path in histo_paths:
        if extract_k(path) == k:
            return path
    raise ValueError("No histo file found for K = %d" % k)


def preflight_check(args):
    """Verify external tools exist before starting, fail fast with a clear list."""
    required = ['python', 'Rscript', 'jellyfish']
    if not args.skip_umi:
        required.append('umi_tools')
    if not args.skip_annotation:
        required += ['kraken2', 'bracken']
    missing = [tool for tool in required if shutil.which(tool) is None]
    if missing:
        raise RuntimeError(
            "Required tools not found on PATH: %s\n"
            "Install them via conda (see setup_conda.py) or adjust PATH."
            % ', '.join(missing)
        )


def stage_umi_extract(args, stage_dir):
    banner("Stage [1/8] umi_tools whitelist + extract: move barcode/UMI into read name")
    r1_out = os.path.join(stage_dir, 'R1_extracted.fq.gz')
    r2_out = os.path.join(stage_dir, 'R2_extracted.fq.gz')
    command = [
        'umi_tools', 'extract',
        '--bc-pattern', args.bc_pattern,
        '--stdin', args.fastq1,
        '--read2-in', args.fastq2,
        '--stdout', r1_out,
        '--read2-out', r2_out,
    ]
    if args.cell_number is not None:
        # High-quality cell filtering: build a cell-barcode whitelist first,
        # then keep only the reads whose barcode is in the whitelist.
        whitelist = os.path.join(stage_dir, 'whitelist.txt')
        run_tool(['umi_tools', 'whitelist',
                  '--stdin', args.fastq1,
                  '--bc-pattern', args.bc_pattern,
                  '--set-cell-number', str(args.cell_number),
                  '--log2stderr'],
                 'umi_tools whitelist', stdout_file=whitelist)
        print("[KmerAuto] Cell barcode whitelist (%d cells) written to %s"
              % (args.cell_number, whitelist))
        command += ['--filter-cell-barcode', '--whitelist', whitelist]
    if args.umi_extra:
        command += shlex.split(args.umi_extra)
    run_tool(command, 'umi_tools extract')
    print("[KmerAuto] Extracted R2 written to %s" % r2_out)
    return r2_out


def stage_remove_duplicates(args, stage_dir, extracted_r2):
    banner("Stage [2/8] RemoveDuplicates: deduplicate by barcode+UMI identifier")
    dedup_fq = os.path.join(stage_dir, 'R2_extracted_duplicate.fq')
    run_python_script(REMOVEDUPLICATES_SCRIPT,
                      ['--input', extracted_r2, '--output', dedup_fq],
                      'RemoveDuplicates')
    print("[KmerAuto] Deduplicated fastq written to %s" % dedup_fq)
    return dedup_fq


def stage_sm_annotation(args, stage_dir, dedup_fq):
    banner("Stage [3/8] smAnnotation: kraken2 + bracken species annotation")
    k2rtool = args.K2Rtool or DEFAULT_K2RTOOL
    if not os.path.isfile(k2rtool):
        raise RuntimeError("kraken2-report tool not found: %s "
                           "(pass --K2Rtool explicitly)" % k2rtool)
    annot_dir = os.path.join(stage_dir, 'smAnnotation')
    run_python_script(SMANNOTATION_SCRIPT,
                      ['--input', dedup_fq, '--db', args.db,
                       '--K2Rtool', k2rtool, '--output', annot_dir],
                      'smAnnotation')
    print("[KmerAuto] Species annotation written to %s" % os.path.join(annot_dir, 'smAnnotation.report'))
    return annot_dir


def stage_jellyfish_count(args, stage_dir, dedup_fq):
    banner("Stage [4/8] jellyfish: k-mer counting for candidate K values %s"
           % ','.join(str(k) for k in args.klist))
    histo_paths = []
    for k in args.klist:
        prefix = os.path.join(stage_dir, '%dmer_counts' % k)
        run_tool(['jellyfish', 'count', '-m', str(k),
                  '-s', args.jf_hash_size, '-t', str(args.threads),
                  '-C', '-o', prefix, dedup_fq],
                 'jellyfish count (K=%d)' % k)
        histo_path = prefix + '.histo'
        run_tool(['jellyfish', 'histo', prefix + '.jf'],
                 'jellyfish histo (K=%d)' % k, stdout_file=histo_path)
        print("[KmerAuto] %d-mer histogram written to %s" % (k, histo_path))
        histo_paths.append(histo_path)
    return histo_paths


def stage_select_best_k(args, stage_dir, histo_paths):
    banner("Stage [5/8] KmerFrequency: automatic best-K selection")
    if args.bestK is not None:
        best_k = args.bestK
        best_histo = find_histo_for_k(histo_paths, best_k)
        print("[KmerAuto] Using user-specified best K = %d" % best_k)
        write_best_k_file(stage_dir, best_k, best_histo, 'user-specified')
        return best_k, best_histo
    if args.no_plot:
        best_k, best_histo, info, reason = select_best_k(histo_paths)
        print("[KmerAuto] Peak summary:")
        for k in sorted(info):
            v = info[k]
            status = " -> qualifies (peak at depth 1)" if v['peak_depth'] == 1 else ""
            print("  %d-mer: peak depth = %d, peak frequency = %d%s"
                  % (k, v['peak_depth'], v['peak_frequency'], status))
        print("[KmerAuto] Best K = %d (rule: %s)" % (best_k, reason))
        write_best_k_file(stage_dir, best_k, best_histo, reason)
        return best_k, best_histo
    run_python_script(KMERFREQUENCY_SCRIPT,
                      ['--input'] + histo_paths + ['--output', stage_dir],
                      'KmerFrequency')
    info = read_key_value_file(os.path.join(stage_dir, 'best_k.txt'))
    best_k = int(info['best_k'])
    best_histo = find_histo_for_k(histo_paths, best_k)
    print("[KmerAuto] Detected best K = %d" % best_k)
    return best_k, best_histo


def stage_kmer_rank(args, stage_dir, best_histo, best_k):
    banner("Stage [6/8] KmerRank: knee-point detection for topkmer")
    if args.topkmer is not None:
        topkmer = args.topkmer
        print("[KmerAuto] Using user-specified topkmer = %d" % topkmer)
        with open(os.path.join(stage_dir, 'topkmer.txt'), 'w') as f:
            f.write("%d\n" % topkmer)
        return topkmer
    run_python_script(KMERRANK_SCRIPT,
                      ['--input', best_histo, '--output', stage_dir],
                      'KmerRank')
    topkmer = read_first_number(os.path.join(stage_dir, 'topkmer.txt'))
    print("[KmerAuto] Detected topkmer = %d (best K = %d)" % (topkmer, best_k))
    return topkmer


def stage_jellyfish_dump(args, stage_dir, best_k):
    banner("Stage [7/8] jellyfish dump: kmer_counts_dumps.fa for best K")
    dumps_fa = os.path.join(stage_dir, 'kmer_counts_dumps.fa')
    run_tool(['jellyfish', 'dump', '-c', os.path.join(stage_dir, '%dmer_counts.jf' % best_k)],
             'jellyfish dump', stdout_file=dumps_fa)
    print("[KmerAuto] K-mer dumps fasta written to %s" % dumps_fa)
    return dumps_fa


def stage_kmer_cell(args, stage_dir, dumps_fa, dedup_fq, best_k, topkmer):
    banner("Stage [8/8] KmerCell: building the cell-by-kmer matrix")
    run_python_script(KMERCELL_SCRIPT,
                      ['--fasta', dumps_fa, '--fastq', dedup_fq,
                       '--topkmer', str(topkmer), '--bestK', str(best_k),
                       '--output', stage_dir],
                      'KmerCell')
    print("[KmerAuto] Cell-by-kmer matrix written to %s"
          % os.path.join(stage_dir, 'kmer_matrix.rds'))


def main(argv):
    if argv is None:
        argv = sys.argv
    parser = argparse.ArgumentParser(
        usage=globals()["__doc__"],
        description=description,
        formatter_class=argparse.RawTextHelpFormatter
    )
    group = parser.add_argument_group("KmerAuto-specific options")
    group.add_argument('--fastq1', type=str, default=None,
                       help="raw R1 fastq(.gz) file (required unless --skip-umi)")
    group.add_argument('--fastq2', type=str, required=True,
                       help="raw R2 fastq(.gz) file (or extracted R2 if --skip-umi)")
    group.add_argument('--bc-pattern', type=str, default=None,
                       help="umi_tools barcode/UMI pattern, e.g. CCCC...NNNNNNNN (20bp barcode + 8bp UMI)")
    group.add_argument('--umi-extra', type=str, default=None,
                       help="extra options passed to umi_tools extract")
    group.add_argument('--cell-number', type=int, default=None,
                       help="number of high-quality cells for umi_tools whitelist "
                            "filtering (e.g. 15000); omit to extract without whitelist")
    group.add_argument('--skip-umi', action='store_true',
                       help="input --fastq2 is already the extracted R2 fastq")
    group.add_argument('--db', type=str, default=None,
                       help="kraken2 database directory (required unless --skip-annotation)")
    group.add_argument('--K2Rtool', type=str, default=None,
                       help="path to kraken2-report tool (default: bundled binary)")
    group.add_argument('--skip-annotation', action='store_true',
                       help="skip the smAnnotation stage")
    group.add_argument('-k', '--klist', type=str, required=True,
                       help="candidate K values, comma-separated, e.g. 11,12,13")
    group.add_argument('--jf-hash-size', type=str, default='100M',
                       help="jellyfish hash size (default 100M)")
    group.add_argument('--threads', type=int, default=4,
                       help="threads for jellyfish (default 4)")
    group.add_argument('--bestK', type=int, default=None,
                       help="force the best K value (skip automatic selection)")
    group.add_argument('--topkmer', type=int, default=None,
                       help="force the number of high count K-mers (skip knee-point detection)")
    group.add_argument('--no-plot', action='store_true',
                       help="skip the KmerFrequency.png plot")
    group.add_argument('-o', '--output', type=str, required=True,
                       help="output folder name")
    args = parser.parse_args()

    # ---- argument validation ----
    if not args.skip_umi:
        if not args.fastq1 or not args.bc_pattern:
            parser.error("--fastq1 and --bc-pattern are required unless --skip-umi is given")
    if not args.skip_annotation and not args.db:
        parser.error("--db is required unless --skip-annotation is given")
    try:
        args.klist = [int(k) for k in args.klist.split(',')]
    except ValueError:
        parser.error("--klist must be comma-separated integers, e.g. 11,12,13")

    preflight_check(args)

    os.makedirs(args.output, exist_ok=True)

    # ---- Stage 1-2: umi_tools extract + RemoveDuplicates ----
    if args.skip_umi:
        if args.fastq2.endswith('.gz'):
            parser.error("--skip-umi requires an uncompressed fastq because "
                         "KmerCell reads plain fastq; gunzip it first or drop "
                         "--skip-umi")
        banner("Stage [1/8][2/8] skipped (--skip-umi): using %s as extracted R2"
               % args.fastq2)
        extracted_r2 = args.fastq2
        dedup_fq = extracted_r2
    else:
        extracted_r2 = stage_umi_extract(args, args.output)
        dedup_fq = stage_remove_duplicates(args, args.output, extracted_r2)

    # ---- Stage 3: species annotation ----
    if args.skip_annotation:
        banner("Stage [3/8] skipped (--skip-annotation)")
    else:
        stage_sm_annotation(args, args.output, dedup_fq)

    # ---- Stage 4: jellyfish counting for all candidate K ----
    histo_paths = stage_jellyfish_count(args, args.output, dedup_fq)

    # ---- Stage 5: best-K selection ----
    best_k, best_histo = stage_select_best_k(args, args.output, histo_paths)

    # ---- Stage 6: topkmer (knee point) ----
    topkmer = stage_kmer_rank(args, args.output, best_histo, best_k)

    # ---- Stage 7: jellyfish dump for the best K ----
    dumps_fa = stage_jellyfish_dump(args, args.output, best_k)

    # ---- Stage 8: cell-by-kmer matrix ----
    stage_kmer_cell(args, args.output, dumps_fa, dedup_fq, best_k, topkmer)

    # ---- Final summary ----
    print("\n" + "=" * 76)
    print("[KmerAuto] Pipeline finished. Key outputs in '%s':" % args.output)
    print("  Best K:              %d  (%s)" % (best_k, os.path.join(args.output, 'best_k.txt')))
    print("  topkmer (knee x):    %d  (%s)" % (topkmer, os.path.join(args.output, 'topkmer.txt')))
    print("  Cell-by-kmer matrix: %s" % os.path.join(args.output, 'kmer_matrix.rds'))
    if not args.skip_annotation:
        print("  Species annotation:  %s" % os.path.join(args.output, 'smAnnotation', 'smAnnotation.report'))
    print("  KmerFrequency plot:  %s" % os.path.join(args.output, 'KmerFrequency.png'))
    print("  KmerRank plot:       %s" % os.path.join(args.output, 'KmersRank.png'))
    print("\nNext step (manual): Seurat downstream analysis on kmer_matrix.rds,")
    print("then run 'mKmer KmerGOn' / 'mKmer KmerGOp' with the marker K-mer table.")
    print("=" * 76)


if __name__ == '__main__':
    sys.exit(main(sys.argv))
