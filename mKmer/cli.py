import sys
import subprocess
import pkg_resources

COMMANDS = """    KmerAuto         run the full pipeline from raw fastq to the cell-by-Kmer matrix
    KmerCell         build the cell-by-Kmer matrix from a jellyfish dump and deduplicated fastq
    KmerFrequency    plot K-mer depth-frequency histograms of multiple candidate K values
    KmerGOn          GO enrichment of marker K-mers at the DNA level (Tomtom vs prodoric + GOMO)
    KmerGOp          GO enrichment of marker K-mers at the protein level (Tomtom vs PROSITE)
    KmerRank         find the knee point of the K-mer rank-abundance curve (topkmer)
    RemoveDuplicates remove duplicate reads by the 29-char barcode_UMI suffix of read names
    smAnnotation     annotate species composition per cell with kraken2 + bracken"""

def main():
    if len(sys.argv) < 2 or sys.argv[1] in ("-h", "--help", "help"):
        print("mKmer: a K-mer embedding algorithm using RNA K-mer matrices for single-microbe RNA-seq")
        print("\nUsage: mKmer <command> [arguments]")
        print("\nCommands:")
        print(COMMANDS)
        print("\nRun 'mKmer <command> --help' for the arguments of a specific command.")
        sys.exit(0 if len(sys.argv) > 1 else 1)
    command = sys.argv[1]
    script_mapping = {
        "KmerAuto": pkg_resources.resource_filename('mKmer.KmerAuto', 'KmerAuto.py'),
        "KmerCell": pkg_resources.resource_filename('mKmer.KmerCell', 'KmerCell.py'),
        "KmerFrequency": pkg_resources.resource_filename('mKmer.KmerFrequency', 'KmerFrequency.py'),
        "KmerGOn": pkg_resources.resource_filename('mKmer.KmerGOn', 'KmerGOn.py'),
        "KmerGOp": pkg_resources.resource_filename('mKmer.KmerGOp', 'KmerGOp.py'),
        "KmerRank": pkg_resources.resource_filename('mKmer.KmerRank', 'KmerRank.py'),
        "RemoveDuplicates": pkg_resources.resource_filename('mKmer.RemoveDuplicates', 'RemoveDuplicates.py'),
        "smAnnotation": pkg_resources.resource_filename('mKmer.smAnnotation', 'smAnnotation.py')
    }
    if command not in script_mapping:
        print(f"Error: Unknown command '{command}'. Available commands: {', '.join(script_mapping.keys())}")
        sys.exit(1)
    script_path = script_mapping[command]
    subprocess.run(["python", script_path] + sys.argv[2:])

if __name__ == "__&#8203;main__":
    main()
