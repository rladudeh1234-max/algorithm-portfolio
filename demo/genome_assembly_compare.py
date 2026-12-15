"""Genome Assembly: Greedy Overlap vs De Bruijn Graph (educational simulation).

Run: python genome_assembly_compare.py
Uses only Python's standard library.
"""

import csv
import random
import time
import tracemalloc
from collections import defaultdict


# 실험 조건: DNA 길이, Read 길이, Read 생성 간격, k-mer 길이
DNA_LENGTHS = [120, 240, 480]
READ_LENGTH = 36
READ_STEP = 12
K = 13
SEED = 2026


def make_dna(length, k, rng):
    """(k-1)-mer가 중복되지 않는 테스트 DNA 생성."""
    for _ in range(1000):
        dna = "".join(rng.choices("ATGC", k=length))
        width = k - 1
        parts = [dna[i:i + width] for i in range(length - width + 1)]
        if len(parts) == len(set(parts)):
            return dna
    raise ValueError("고유한 테스트 DNA 생성 실패: k 값을 늘리세요.")


def make_reads(dna, read_length, step, rng):
    """원본 DNA에서 겹치는 Short Reads를 생성한 뒤 순서를 섞음."""
    if read_length > len(dna):
        raise ValueError("Read 길이는 DNA 길이 이하여야 합니다.")
    if not (1 <= step <= read_length):
        raise ValueError("Read 간격은 1 이상 Read 길이 이하여야 합니다.")

    starts = list(range(0, len(dna) - read_length + 1, step))
    if starts[-1] != len(dna) - read_length:
        starts.append(len(dna) - read_length)
    reads = [dna[i:i + read_length] for i in starts]
    rng.shuffle(reads)
    return reads


def overlap(a, b, min_overlap):
    """a의 끝과 b의 시작이 일치하는 가장 긴 길이 계산."""
    for n in range(min(len(a), len(b)), min_overlap - 1, -1):
        if a[-n:] == b[:n]:
            return n
    return 0


def naive_greedy_assembly(reads, min_overlap):
    """가장 긴 중첩을 반복 선택하는 Greedy Overlap 조립."""
    pieces = list(set(reads))

    while len(pieces) > 1:
        best_size, best_pair = 0, None
        for i, a in enumerate(pieces):
            for j, b in enumerate(pieces):
                if i == j:
                    continue
                size = overlap(a, b, min_overlap)
                if size > best_size:
                    best_size, best_pair = size, (i, j)

        if best_pair is None:
            break  # 조건에 맞는 중첩이 없어 더 이상 연결 불가

        i, j = best_pair
        merged = pieces[i] + pieces[j][best_size:]
        pieces = [p for index, p in enumerate(pieces) if index not in (i, j)]
        # 이미 병합된 서열 내부에 포함된 Read는 제거
        pieces = [p for p in pieces if p not in merged]
        pieces.append(merged)

    return pieces[0] if len(pieces) == 1 else None


def de_bruijn_assembly(reads, k):
    """k-mer -> De Bruijn Graph -> Hierholzer Eulerian Path."""
    if k < 2 or any(len(r) < k for r in reads):
        raise ValueError("k는 2 이상이고 모든 Read 길이 이하여야 합니다.")

    # 서로 겹치는 Reads에서 중복 관측한 동일 k-mer를 하나로 처리.
    # 교육용: 원본에 같은 (k-1)-mer가 반복되지 않는 데이터만 사용.
    kmers = {read[i:i + k] for read in reads for i in range(len(read) - k + 1)}
    graph = defaultdict(list)
    in_degree, out_degree = defaultdict(int), defaultdict(int)

    for mer in sorted(kmers):
        u, v = mer[:-1], mer[1:]
        graph[u].append(v)
        out_degree[u] += 1
        in_degree[v] += 1

    nodes = set(in_degree) | set(out_degree)
    starts = [v for v in nodes if out_degree[v] - in_degree[v] == 1]
    ends = [v for v in nodes if in_degree[v] - out_degree[v] == 1]
    if len(starts) != 1 or len(ends) != 1:
        return None
    if any(abs(in_degree[v] - out_degree[v]) > 1 for v in nodes):
        return None

    stack, path = [starts[0]], []
    while stack:
        v = stack[-1]
        if graph[v]:
            stack.append(graph[v].pop())
        else:
            path.append(stack.pop())

    path.reverse()
    if len(path) != len(kmers) + 1:
        return None  # 모든 edge를 하나의 경로로 연결하지 못함

    return path[0] + "".join(node[-1] for node in path[1:])


def measure(fn, *args):
    """실행 시간(초)과 Python 할당 메모리 피크(KiB) 측정."""
    tracemalloc.start()
    start = time.perf_counter()
    result = fn(*args)
    elapsed_ms = (time.perf_counter() - start) * 1000
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    return result, elapsed_ms, peak / 1024


def main():
    rng = random.Random(SEED)
    records = []

    for length in DNA_LENGTHS:
        original = make_dna(length, K, rng)
        reads = make_reads(original, READ_LENGTH, READ_STEP, rng)
        print(f"\n[원본 DNA {length}bp / Reads {len(reads)}개]")

        for name, fn, args in [
            ("Naive Greedy", naive_greedy_assembly, (reads, K - 1)),
            ("De Bruijn Graph", de_bruijn_assembly, (reads, K)),
        ]:
            assembled, ms, peak_kib = measure(fn, *args)
            correct = assembled == original
            print(f"{name:16} | 시간 {ms:9.3f} ms | 메모리 {peak_kib:8.1f} KiB | 정확 복원 {correct}")
            records.append({
                "dna_length": length,
                "read_count": len(reads),
                "algorithm": name,
                "time_ms": round(ms, 3),
                "peak_kib": round(peak_kib, 1),
                "assembled_length": len(assembled) if assembled else 0,
                "exact_match": correct,
            })
            if not correct:
                print("  복원 실패 (조립 결과):", assembled)

    with open("comparison_results.csv", "w", newline="", encoding="utf-8-sig") as f:
        writer = csv.DictWriter(f, fieldnames=records[0].keys())
        writer.writeheader()
        writer.writerows(records)
    print("\n비교 결과를 comparison_results.csv에 저장했습니다.")


if __name__ == "__main__":
    main()
