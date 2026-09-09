#!/usr/bin/env python
import argparse
import os
import subprocess
import tempfile
import shutil
import csv
from collections import Counter
from pathlib import Path
from multiprocessing import Pool
from Bio import SeqIO

def parse_arguments():
    parser = argparse.ArgumentParser(description="Correct phage contigs by detecting and removing concatemers and DTRs")
    parser.add_argument('--fasta', type=str, required=True, help="Path to input FASTA file with multiple contigs")
    parser.add_argument('--out_fasta', type=str, required=True, help="Path to output corrected FASTA file")
    parser.add_argument('--out_concatemer_report', type=str, required=True, help="Path to output concatemer CSV report")
    parser.add_argument('--out_dtr_report', type=str, required=True, help="Path to output DTR CSV report")
    parser.add_argument('--threads', type=int, default=1, help="Number of threads for parallel processing (default: 1)")
    parser.add_argument('--min_identity', type=float, default=95, help="Minimum percent identity for BLAST (default: 95)")
    parser.add_argument('--min_repeat', type=float, default=90, help="Min repeat threshold for concatemers (default: 90)")
    parser.add_argument('--min_coverage', type=float, default=90, help="Min coverage threshold for concatemers (default: 90)")
    parser.add_argument('--max_distance', type=int, default=20, help="Max distance from ends for DTRs (default: 20)")
    parser.add_argument('--script_dir', type=str, default=None, help="Directory containing break_*.py scripts (default: same as this script)")
    return parser.parse_args()

def run_blast(fasta_file, blast_output):
    """Run BLAST self-alignment on a single contig FASTA file."""
    cmd = [
        "blastn", "-query", fasta_file, "-subject", fasta_file,
        "-outfmt", "6 qseqid sseqid pident length qstart qend qlen sstart send slen",
    ]
    with open(blast_output, "w") as output_handle:
        subprocess.run(cmd, check=True, stdout=output_handle, stderr=subprocess.PIPE, text=True)

def exception_text(error):
    """Include captured command output in worker failure diagnostics."""
    message = str(error)
    if isinstance(error, subprocess.CalledProcessError):
        stderr = error.stderr.decode() if isinstance(error.stderr, bytes) else error.stderr
        if stderr and stderr.strip():
            message = f"{message}; stderr: {stderr.strip()}"
    return message

def staged_output(destination):
    """Create a temporary file on the destination filesystem for atomic replace."""
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    handle = tempfile.NamedTemporaryFile(
        mode="w", prefix=f".{destination.name}.", suffix=".tmp",
        dir=destination.parent, delete=False,
    )
    handle.close()
    return Path(handle.name)

def validate_result(input_record, result):
    """Validate IDs and length transitions for one successfully processed contig."""
    contig_id = input_record.id
    corrected = result["corrected_record"]
    concatemer = result["concatemer_report"]
    dtr = result["dtr_report"]

    if corrected.id != contig_id:
        raise ValueError(f"Corrected FASTA ID changed from {contig_id!r} to {corrected.id!r}")
    if concatemer.get("contig_id") != contig_id or dtr.get("contig_id") != contig_id:
        raise ValueError(f"Correction report ID mismatch for {contig_id!r}")
    if not corrected.seq:
        raise ValueError(f"Correction produced an empty sequence for {contig_id!r}")

    original_length = len(input_record.seq)
    concatemer_original = int(concatemer["original_length"])
    concatemer_corrected = int(concatemer["corrected_length"])
    dtr_original = int(dtr["original_length"])
    dtr_corrected = int(dtr["corrected_length"])
    if concatemer_original != original_length:
        raise ValueError(f"Concatemer input length mismatch for {contig_id!r}")
    if dtr_original != concatemer_corrected:
        raise ValueError(f"DTR input length mismatch for {contig_id!r}")
    if dtr_corrected != len(corrected.seq):
        raise ValueError(f"Final corrected length mismatch for {contig_id!r}")
    for stage, row, before, after in (
        ("concatemer", concatemer, concatemer_original, concatemer_corrected),
        ("DTR", dtr, dtr_original, dtr_corrected),
    ):
        if after != before and row.get("status") != "corrected":
            raise ValueError(
                f"{stage} length changed without a corrected report for {contig_id!r}"
            )

def process_single_contig(contig_data):
    """Process a single contig through concatemer and DTR correction pipeline."""
    contig_id, seq_record, args, script_dir, temp_base_dir = contig_data
    
    # Create temporary directory for this contig
    temp_dir = tempfile.mkdtemp(dir=temp_base_dir, prefix=f"contig_{contig_id}_")
    
    stage = "initialization"
    try:
        # Paths for temporary files
        input_fasta = os.path.join(temp_dir, "input.fasta")
        blast1_output = os.path.join(temp_dir, "blast1.txt")
        concatemer_fasta = os.path.join(temp_dir, "concatemer.fasta")
        concatemer_report = os.path.join(temp_dir, "concatemer.csv")
        blast2_output = os.path.join(temp_dir, "blast2.txt")
        dtr_fasta = os.path.join(temp_dir, "dtr.fasta")
        dtr_report = os.path.join(temp_dir, "dtr.csv")
        
        # Write single contig to file
        stage = "writing input FASTA"
        SeqIO.write([seq_record], input_fasta, "fasta")
        
        # Step 1: First BLAST
        stage = "initial self-BLAST"
        run_blast(input_fasta, blast1_output)
        
        # Step 2: Break concatemers
        break_concatemers_script = os.path.join(script_dir, "break_concatemers.py")
        cmd_concatemer = [
            'python', break_concatemers_script,
            '--blast', blast1_output,
            '--fasta', input_fasta,
            '--out_report', concatemer_report,
            '--out_fasta', concatemer_fasta,
            '--min_identity', str(args.min_identity),
            '--min_repeat', str(args.min_repeat),
            '--min_coverage', str(args.min_coverage)
        ]
        stage = "concatemer correction"
        subprocess.run(cmd_concatemer, check=True, capture_output=True)
        
        # Step 3: Second BLAST on concatemer-corrected sequence
        stage = "post-concatemer self-BLAST"
        run_blast(concatemer_fasta, blast2_output)
        
        # Step 4: Break terminal repeats
        break_dtr_script = os.path.join(script_dir, "break_terminal_repeats.py")
        cmd_dtr = [
            'python', break_dtr_script,
            '--blast', blast2_output,
            '--fasta', concatemer_fasta,
            '--out_report', dtr_report,
            '--out_fasta', dtr_fasta,
            '--min_identity', str(args.min_identity),
            '--max_distance', str(args.max_distance)
        ]
        stage = "DTR correction"
        subprocess.run(cmd_dtr, check=True, capture_output=True)
        
        # Read results
        stage = "reading correction outputs"
        corrected_record = next(SeqIO.parse(dtr_fasta, "fasta"))
        
        with open(concatemer_report, 'r') as f:
            reader = csv.DictReader(f)
            concatemer_row = next(reader)
        
        with open(dtr_report, 'r') as f:
            reader = csv.DictReader(f)
            dtr_row = next(reader)
        
        return {
            'contig_id': contig_id,
            'corrected_record': corrected_record,
            'concatemer_report': concatemer_row,
            'dtr_report': dtr_row,
            'success': True
        }
        
    except Exception as e:
        return {
            'contig_id': contig_id,
            'stage': stage,
            'original_length': len(seq_record.seq),
            'error': exception_text(e),
            'success': False
        }
    
    finally:
        # Clean up temporary directory
        try:
            shutil.rmtree(temp_dir)
        except:
            pass

def main():
    args = parse_arguments()
    
    # Determine script directory
    if args.script_dir is None:
        script_dir = os.path.dirname(os.path.abspath(__file__))
    else:
        script_dir = args.script_dir
    
    # Load all contigs
    print("Loading contigs from input FASTA...", flush=True)
    contigs = list(SeqIO.parse(args.fasta, "fasta"))
    total_contigs = len(contigs)
    if not contigs:
        raise ValueError(f"Input FASTA contains no sequences: {args.fasta}")
    input_ids = [record.id for record in contigs]
    duplicate_ids = sorted(
        contig_id for contig_id, count in Counter(input_ids).items() if count > 1
    )
    if duplicate_ids:
        raise ValueError("Duplicate input contig ID(s): " + ", ".join(duplicate_ids[:10]))
    print(f"Loaded {total_contigs} contigs", flush=True)
    
    # Create temporary base directory
    temp_base_dir = tempfile.mkdtemp(prefix="phage_correction_")
    
    try:
        # Prepare data for parallel processing
        contig_data = [
            (record.id, record, args, script_dir, temp_base_dir)
            for record in contigs
        ]
        
        # Process contigs
        print(f"Processing contigs with {args.threads} threads...", flush=True)
        results = []
        
        processed_count = 0
        
        if args.threads > 1:
            with Pool(args.threads) as pool:
                for result in pool.imap_unordered(process_single_contig, contig_data):
                    results.append(result)
                    processed_count += 1
                    if processed_count % 100 == 0 or processed_count == total_contigs:
                        remaining = total_contigs - processed_count
                        print(f"Processed {processed_count}/{total_contigs} contigs. Remaining: {remaining}", flush=True)
        else:
            for data in contig_data:
                result = process_single_contig(data)
                results.append(result)
                processed_count += 1
                if processed_count % 100 == 0 or processed_count == total_contigs:
                    remaining = total_contigs - processed_count
                    print(f"Processed {processed_count}/{total_contigs} contigs. Remaining: {remaining}", flush=True)
        
        # Filter and restore input order after unordered multiprocessing.
        successful_results = [r for r in results if r['success']]
        failed_results = [r for r in results if not r['success']]
        by_id = {result['contig_id']: result for result in successful_results}
        
        if failed_results:
            print(f"\nERROR: {len(failed_results)} contigs failed processing:", flush=True)
            for failure in sorted(failed_results, key=lambda item: item['contig_id']):
                print(
                    f"  - {failure['contig_id']} (length={failure['original_length']}, "
                    f"stage={failure['stage']}): {failure['error']}", flush=True,
                )
            raise RuntimeError(
                f"Correction failed for {len(failed_results)}/{total_contigs} contigs; "
                "no output files were published"
            )

        result_ids = [result['contig_id'] for result in successful_results]
        if len(result_ids) != total_contigs or set(result_ids) != set(input_ids):
            missing = sorted(set(input_ids) - set(result_ids))
            unexpected = sorted(set(result_ids) - set(input_ids))
            raise ValueError(
                f"Correction result ID/count mismatch; missing={missing[:10]}, "
                f"unexpected={unexpected[:10]}"
            )
        successful_results = [by_id[contig_id] for contig_id in input_ids]
        for input_record, result in zip(contigs, successful_results):
            validate_result(input_record, result)
        
        print(f"\nSuccessfully processed {len(successful_results)} contigs", flush=True)
        
        # Stage all outputs without altering any existing published files.
        staged_fasta = staged_output(args.out_fasta)
        staged_concatemer = staged_output(args.out_concatemer_report)
        staged_dtr = staged_output(args.out_dtr_report)
        staged_paths = [staged_fasta, staged_concatemer, staged_dtr]
        print("Staging corrected FASTA file...", flush=True)
        corrected_records = [r['corrected_record'] for r in successful_results]
        written = SeqIO.write(corrected_records, staged_fasta, "fasta")
        if written != total_contigs:
            raise ValueError(f"Wrote {written} corrected records; expected {total_contigs}")
        
        # Combine concatemer reports
        print("Writing combined concatemer report...", flush=True)
        concatemer_reports = [r['concatemer_report'] for r in successful_results]
        if concatemer_reports:
            with open(staged_concatemer, 'w', newline='') as f:
                fieldnames = concatemer_reports[0].keys()
                writer = csv.DictWriter(f, fieldnames=fieldnames)
                writer.writeheader()
                writer.writerows(concatemer_reports)
        
        # Combine DTR reports
        print("Writing combined DTR report...", flush=True)
        dtr_reports = [r['dtr_report'] for r in successful_results]
        if dtr_reports:
            with open(staged_dtr, 'w', newline='') as f:
                fieldnames = dtr_reports[0].keys()
                writer = csv.DictWriter(f, fieldnames=fieldnames)
                writer.writeheader()
                writer.writerows(dtr_reports)
        
        # Calculate statistics
        print("\n" + "="*60, flush=True)
        print("CORRECTION SUMMARY", flush=True)
        print("="*60, flush=True)
        
        # Concatemer statistics
        concatemers_corrected = sum(1 for r in concatemer_reports if r['status'] == 'corrected')
        total_bp_removed_concatemers = sum(
            int(r['original_length']) - int(r['corrected_length'])
            for r in concatemer_reports if r['status'] == 'corrected'
        )
        print(f"\nConcatemers:", flush=True)
        print(f"  Contigs corrected: {concatemers_corrected}/{len(successful_results)}", flush=True)
        print(f"  Total bp removed: {total_bp_removed_concatemers:,}", flush=True)
        if concatemers_corrected > 0:
            avg_bp = total_bp_removed_concatemers / concatemers_corrected
            print(f"  Average bp removed per corrected contig: {avg_bp:.1f}", flush=True)
        
        # DTR statistics
        dtrs_corrected = sum(1 for r in dtr_reports if r['status'] == 'corrected')
        total_bp_removed_dtrs = sum(
            int(r['original_length']) - int(r['corrected_length'])
            for r in dtr_reports if r['status'] == 'corrected'
        )
        print(f"\nDirect Terminal Repeats:", flush=True)
        print(f"  Contigs corrected: {dtrs_corrected}/{len(successful_results)}", flush=True)
        print(f"  Total bp removed: {total_bp_removed_dtrs:,}", flush=True)
        if dtrs_corrected > 0:
            avg_bp = total_bp_removed_dtrs / dtrs_corrected
            print(f"  Average bp removed per corrected contig: {avg_bp:.1f}", flush=True)
        
        # Overall statistics
        total_corrections = sum(
            1 for r in successful_results 
            if r['concatemer_report']['status'] == 'corrected' or r['dtr_report']['status'] == 'corrected'
        )
        total_bp_removed = total_bp_removed_concatemers + total_bp_removed_dtrs
        print(f"\nOverall:", flush=True)
        print(f"  Total contigs modified: {total_corrections}/{len(successful_results)}", flush=True)
        print(f"  Total bp removed: {total_bp_removed:,}", flush=True)

        # Publish only after every contig and all three staged outputs validate.
        for staged, destination in zip(
            staged_paths,
            (args.out_fasta, args.out_concatemer_report, args.out_dtr_report),
        ):
            if not staged.is_file() or staged.stat().st_size == 0:
                raise ValueError(f"Staged output is missing or empty: {staged}")
            os.replace(staged, destination)
        staged_paths = []
        
        print("\n" + "="*60, flush=True)
        print(f"Output files:", flush=True)
        print(f"  Corrected FASTA: {args.out_fasta}", flush=True)
        print(f"  Concatemer report: {args.out_concatemer_report}", flush=True)
        print(f"  DTR report: {args.out_dtr_report}", flush=True)
        print("="*60, flush=True)
        
    finally:
        for staged in locals().get("staged_paths", []):
            try:
                staged.unlink()
            except FileNotFoundError:
                pass
        # Clean up temporary base directory
        print("\nCleaning up temporary files...", flush=True)
        try:
            shutil.rmtree(temp_base_dir)
        except:
            pass
    
    print("\nAnalysis complete!", flush=True)

if __name__ == "__main__":
    main()
