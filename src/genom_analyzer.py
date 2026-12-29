# CMPE 300 - Project 2: MPI-Based Parallel Genome Analysis Algorithm
# Ahmet Meriç Kızıltaş - 2022400225

import argparse
import math
import sys
from mpi4py import MPI

# Message tags used in point-to-point MPI communication
TAG_INIT = 0
TAG_TASK = 1
TAG_RESULT = 2
TAG_STOP = 3

# Divisor between 5 and 15 used to split sequences into packets in Patterns 2 and 3
CHUNK_DIVISOR = 10

# Only A, C, G, and T are valid nucleotide bases after preprocessing
VALID_BASES = {"A", "C", "G", "T"}


def parse_arguments():
    # Read command-line flags; support both single-dash (table) and double-dash (example)
    parser = argparse.ArgumentParser(description="MPI-Based Parallel Genome Analysis")
    parser.add_argument("-seq", "--seq", required=True, help="Path to DNA sequences file")
    parser.add_argument("-motifs", "--motifs", required=True, help="Path to target motifs file")
    parser.add_argument(
        "-pattern",
        "--pattern",
        type=int,
        choices=[1, 2, 3],
        required=True,
        help="MPI communication pattern number (1, 2 or 3)",
    )
    return parser.parse_args()


def is_valid_process_count(pattern, size):
    # Pattern 1 needs >= 3, Pattern 2 needs 4, Pattern 3 needs 1 + 3i with i >= 2
    if pattern == 1:
        return size >= 3
    if pattern == 2:
        return size == 4
    return size >= 7 and (size - 1) % 3 == 0


def read_sequences(seq_file_path):
    # Read sequences.txt where each row is <SEQ_ID> <RAW_DNA_SEQUENCE>
    raw_sequences = []
    with open(seq_file_path, "r", encoding="utf-8") as seq_file:
        for line in seq_file:
            stripped_line = line.strip()
            if not stripped_line:
                continue
            # Split only at the first whitespace because raw DNA strings contain spaces
            parts = stripped_line.split(None, 1)
            raw_dna = parts[1] if len(parts) > 1 else ""
            raw_sequences.append(raw_dna)
    return raw_sequences


def read_motifs(motifs_file_path):
    # Read motifs.txt line by line in the original file order
    motifs = []
    with open(motifs_file_path, "r", encoding="utf-8") as motifs_file:
        for line in motifs_file:
            stripped_line = line.strip()
            if stripped_line:
                motifs.append(stripped_line.upper())
    return motifs


def preprocess_sequence(raw_sequence):
    # Convert to uppercase and keep only A, C, G, T; drop spaces, punctuation, and N/X
    cleaned_bases = []
    for character in raw_sequence.upper():
        if character in VALID_BASES:
            cleaned_bases.append(character)
    return "".join(cleaned_bases)


def count_motif_matches(cleaned_sequence, motif):
    # Slide a window of length L from left to right and count windows with <= 1 mismatch
    motif_length = len(motif)
    match_count = 0
    num_windows = len(cleaned_sequence) - motif_length + 1

    for start_pos in range(num_windows):
        mismatch_count = 0
        for offset in range(motif_length):
            if cleaned_sequence[start_pos + offset] != motif[offset]:
                mismatch_count += 1
                # Stop comparing this window once mismatches exceed k = 1
                if mismatch_count > 1:
                    break
        if mismatch_count <= 1:
            match_count += 1
    return match_count


def compute_fingerprint_vector(cleaned_sequence, motifs):
    # Build the Genetic Fingerprint Vector V_i of length M for one organism
    fingerprint_vector = []
    for motif in motifs:
        matches = count_motif_matches(cleaned_sequence, motif)
        fingerprint_vector.append(matches)
    return fingerprint_vector


def calculate_tmf_and_sp(fingerprint_vectors, num_motifs):
    # Calculate Total Motif Frequency (sum) and Sequence Prevalence (count > 0)
    total_motif_frequency = [0] * num_motifs
    sequence_prevalence = [0] * num_motifs

    for vector in fingerprint_vectors:
        for motif_idx in range(num_motifs):
            count = vector[motif_idx]
            total_motif_frequency[motif_idx] += count
            if count > 0:
                sequence_prevalence[motif_idx] += 1

    return total_motif_frequency, sequence_prevalence


def split_into_chunks(sequence_list, divisor=CHUNK_DIVISOR):
    # Divide sequences into packets of size ceil(len / divisor) so packet count stays <= divisor
    total_count = len(sequence_list)
    if total_count == 0:
        return []
    chunk_size = max(1, math.ceil(total_count / divisor))
    chunks = []
    for start_idx in range(0, total_count, chunk_size):
        chunks.append(sequence_list[start_idx : start_idx + chunk_size])
    return chunks


def divide_among_pipelines(sequence_list, num_pipelines):
    # Split all sequences into one block per pipeline with nearly equal sizes
    total_count = len(sequence_list)
    base_block_size = total_count // num_pipelines
    extra_items = total_count % num_pipelines

    pipeline_blocks = []
    current_idx = 0
    for pipeline_idx in range(num_pipelines):
        block_size = base_block_size + (1 if pipeline_idx < extra_items else 0)
        pipeline_blocks.append(sequence_list[current_idx : current_idx + block_size])
        current_idx += block_size
    return pipeline_blocks


def print_final_results(motifs, total_motif_frequency, sequence_prevalence):
    # Only the Manager calls this function to print TMF and SP in the required format
    print("Total Motif Frequency (TMF)")
    for motif_idx, motif in enumerate(motifs):
        print(f"{motif}: {total_motif_frequency[motif_idx]}")

    print()
    print("Sequence Prevalence (SP)")
    for motif_idx, motif in enumerate(motifs):
        print(f"{motif}: {sequence_prevalence[motif_idx]}")


def run_pattern_1(comm, rank, size, seq_path, motifs_path):
    # Pattern #1: Dynamic Task Pool (1 Manager + at least 2 Workers)
    if rank == 0:
        raw_sequences = read_sequences(seq_path)
        motifs = read_motifs(motifs_path)
        num_sequences = len(raw_sequences)

        # Send the motifs list to every worker before starting task distribution
        for worker_rank in range(1, size):
            comm.send(motifs, dest=worker_rank, tag=TAG_INIT)

        next_seq_idx = 0
        active_workers = 0

        # First, send 1 DNA sequence to each worker (or STOP if there are fewer sequences)
        for worker_rank in range(1, size):
            if next_seq_idx < num_sequences:
                comm.send(raw_sequences[next_seq_idx], dest=worker_rank, tag=TAG_TASK)
                next_seq_idx += 1
                active_workers += 1
            else:
                comm.send(None, dest=worker_rank, tag=TAG_STOP)

        collected_vectors = []
        status = MPI.Status()

        # Receive results from whichever worker finishes first and give it the next sequence
        while active_workers > 0:
            fingerprint_vector = comm.recv(source=MPI.ANY_SOURCE, tag=TAG_RESULT, status=status)
            finished_worker = status.Get_source()
            collected_vectors.append(fingerprint_vector)

            if next_seq_idx < num_sequences:
                comm.send(raw_sequences[next_seq_idx], dest=finished_worker, tag=TAG_TASK)
                next_seq_idx += 1
            else:
                comm.send(None, dest=finished_worker, tag=TAG_STOP)
                active_workers -= 1

        global_tmf, global_sp = calculate_tmf_and_sp(collected_vectors, len(motifs))
        print_final_results(motifs, global_tmf, global_sp)

    else:
        # Worker: receive motifs once, then process sequences until STOP arrives
        motifs = comm.recv(source=0, tag=TAG_INIT)
        status = MPI.Status()

        while True:
            raw_sequence = comm.recv(source=0, tag=MPI.ANY_TAG, status=status)
            if status.Get_tag() == TAG_STOP:
                break
            cleaned_sequence = preprocess_sequence(raw_sequence)
            fingerprint_vector = compute_fingerprint_vector(cleaned_sequence, motifs)
            # Sending the vector back also tells the Manager this worker is free again
            comm.send(fingerprint_vector, dest=0, tag=TAG_RESULT)


def run_pipeline_preprocessor(comm, source_rank, next_stage_rank):
    # Stage 1 of a pipeline: clean raw DNA sequences in each packet and pass to Stage 2
    status = MPI.Status()
    while True:
        raw_packet = comm.recv(source=source_rank, tag=MPI.ANY_TAG, status=status)
        if status.Get_tag() == TAG_STOP:
            comm.send(None, dest=next_stage_rank, tag=TAG_STOP)
            break
        cleaned_packet = [preprocess_sequence(raw_seq) for raw_seq in raw_packet]
        comm.send(cleaned_packet, dest=next_stage_rank, tag=TAG_TASK)


def run_pipeline_matcher(comm, prev_stage_rank, next_stage_rank):
    # Stage 2 of a pipeline: match motifs on cleaned packets and pass vectors to Stage 3
    motifs = comm.recv(source=0, tag=TAG_INIT)
    status = MPI.Status()
    while True:
        cleaned_packet = comm.recv(source=prev_stage_rank, tag=MPI.ANY_TAG, status=status)
        if status.Get_tag() == TAG_STOP:
            comm.send(None, dest=next_stage_rank, tag=TAG_STOP)
            break
        vector_packet = [
            compute_fingerprint_vector(cleaned_seq, motifs) for cleaned_seq in cleaned_packet
        ]
        comm.send(vector_packet, dest=next_stage_rank, tag=TAG_TASK)


def run_pipeline_aggregator(comm, prev_stage_rank):
    # Stage 3 of a pipeline: collect fingerprint vectors from all packets,
    # then compute TMF and SP and send them back to the Manager (Rank 0)
    num_motifs = comm.recv(source=0, tag=TAG_INIT)
    accumulated_vectors = []
    status = MPI.Status()

    while True:
        vector_packet = comm.recv(source=prev_stage_rank, tag=MPI.ANY_TAG, status=status)
        if status.Get_tag() == TAG_STOP:
            break
        accumulated_vectors.extend(vector_packet)

    tmf_result, sp_result = calculate_tmf_and_sp(accumulated_vectors, num_motifs)
    comm.send((tmf_result, sp_result), dest=0, tag=TAG_RESULT)


def run_pattern_2(comm, rank, seq_path, motifs_path):
    # Pattern #2: 3-Stage Linear Pipeline (Rank 0 Manager + Ranks 1, 2, 3 Stages)
    if rank == 0:
        raw_sequences = read_sequences(seq_path)
        motifs = read_motifs(motifs_path)

        # Send motifs to Matcher (Rank 2) and motif count to Aggregator (Rank 3)
        comm.send(motifs, dest=2, tag=TAG_INIT)
        comm.send(len(motifs), dest=3, tag=TAG_INIT)

        # Split sequences into packets and feed them one by one into Worker 1
        packets = split_into_chunks(raw_sequences, CHUNK_DIVISOR)
        for packet in packets:
            comm.send(packet, dest=1, tag=TAG_TASK)
        comm.send(None, dest=1, tag=TAG_STOP)

        # Receive final global TMF and SP from Worker 3
        global_tmf, global_sp = comm.recv(source=3, tag=TAG_RESULT)
        print_final_results(motifs, global_tmf, global_sp)

    elif rank == 1:
        run_pipeline_preprocessor(comm, source_rank=0, next_stage_rank=2)
    elif rank == 2:
        run_pipeline_matcher(comm, prev_stage_rank=1, next_stage_rank=3)
    elif rank == 3:
        run_pipeline_aggregator(comm, prev_stage_rank=2)


def run_pattern_3(comm, rank, size, seq_path, motifs_path):
    # Pattern #3: Multiple Independent Parallel Pipelines (-n = 1 + 3i, i >= 2)
    num_pipelines = (size - 1) // 3

    if rank == 0:
        raw_sequences = read_sequences(seq_path)
        motifs = read_motifs(motifs_path)
        num_motifs = len(motifs)

        # Send motifs to each Matcher (3p + 2) and motif count to each Aggregator (3p + 3)
        for pipeline_idx in range(num_pipelines):
            matcher_rank = 3 * pipeline_idx + 2
            aggregator_rank = 3 * pipeline_idx + 3
            comm.send(motifs, dest=matcher_rank, tag=TAG_INIT)
            comm.send(num_motifs, dest=aggregator_rank, tag=TAG_INIT)

        # Step 1 of partitioning: divide all sequences into one block per pipeline
        pipeline_blocks = divide_among_pipelines(raw_sequences, num_pipelines)

        # Step 2 of partitioning: split each block into smaller micro-chunks
        pipeline_micro_chunks = [
            split_into_chunks(block, CHUNK_DIVISOR) for block in pipeline_blocks
        ]

        # Send micro-chunks in round-robin order so all pipelines start working together
        max_num_chunks = max((len(chunks) for chunks in pipeline_micro_chunks), default=0)
        for chunk_round in range(max_num_chunks):
            for pipeline_idx in range(num_pipelines):
                if chunk_round < len(pipeline_micro_chunks[pipeline_idx]):
                    preprocessor_rank = 3 * pipeline_idx + 1
                    comm.send(
                        pipeline_micro_chunks[pipeline_idx][chunk_round],
                        dest=preprocessor_rank,
                        tag=TAG_TASK,
                    )

        # Send STOP to the first stage of every pipeline after all micro-chunks are sent
        for pipeline_idx in range(num_pipelines):
            preprocessor_rank = 3 * pipeline_idx + 1
            comm.send(None, dest=preprocessor_rank, tag=TAG_STOP)

        # Receive partial TMF and SP from each pipeline's Aggregator and add them element-wise
        global_tmf = [0] * num_motifs
        global_sp = [0] * num_motifs
        for pipeline_idx in range(num_pipelines):
            aggregator_rank = 3 * pipeline_idx + 3
            partial_tmf, partial_sp = comm.recv(source=aggregator_rank, tag=TAG_RESULT)
            for motif_idx in range(num_motifs):
                global_tmf[motif_idx] += partial_tmf[motif_idx]
                global_sp[motif_idx] += partial_sp[motif_idx]

        print_final_results(motifs, global_tmf, global_sp)

    else:
        # Find which fixed stage (0: Preprocessor, 1: Matcher, 2: Aggregator) this rank runs
        stage_role = (rank - 1) % 3
        if stage_role == 0:
            run_pipeline_preprocessor(comm, source_rank=0, next_stage_rank=rank + 1)
        elif stage_role == 1:
            run_pipeline_matcher(comm, prev_stage_rank=rank - 1, next_stage_rank=rank + 1)
        else:
            run_pipeline_aggregator(comm, prev_stage_rank=rank - 1)


def main():
    args = parse_arguments()
    comm = MPI.COMM_WORLD
    rank = comm.Get_rank()
    size = comm.Get_size()

    if not is_valid_process_count(args.pattern, size):
        if rank == 0:
            sys.stderr.write(
                f"Invalid number of processes ({size}) for pattern {args.pattern}. "
                "Expected: n >= 3 (Pattern 1), n = 4 (Pattern 2), or n = 1 + 3i with i >= 2 (Pattern 3).\n"
            )
        return

    if args.pattern == 1:
        run_pattern_1(comm, rank, size, args.seq, args.motifs)
    elif args.pattern == 2:
        run_pattern_2(comm, rank, args.seq, args.motifs)
    elif args.pattern == 3:
        run_pattern_3(comm, rank, size, args.seq, args.motifs)


if __name__ == "__main__":
    main()
