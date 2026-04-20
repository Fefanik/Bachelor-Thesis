import argparse
import os
import re
import json
import numpy as np
import subprocess
from collections import defaultdict

SubtestFlag = 0

PRNG_INFO = {
    "MaC":        (1,   32),
    "Xorshift32": (1,   32),
    "Fib":        (2,   32),
    "MidSqr":     (1,   32),
    "LagFib":     (49,  32),
    "Lcg32":      (1,   32),
    "Lcg64":      (1,   64),
    "JavaRandom": (1,   48),
    "LagFibGood": (55,  32),
    "LagFib4":    (256, 32)
}

def write_prng_seeds(name):
    count, bits = PRNG_INFO[name]
    bytes_per_seed = bits // 8

    inf = open("/dev/urandom", "rb")
    outf = open("communication_directory/seeds", "wb")

    for _ in range(count):
        outf.write(inf.read(bytes_per_seed))

    inf.close()
    outf.close()
def sidak(alpha, k):
    return 1 - (1 - alpha) ** (1 / k)

def pmin(vals):
    return min(vals) if vals else 1.0

def build_unknown_fingerprint(jsons):
    ALPHA = 0.0001
    TEST_SUBTEST_COUNT = {
        "Frequency": 1, "BlockFrequency": 1, "Runs": 1, "Rank": 1, "LongestRun": 1,
        "Overlapping": 1, "Universal": 1, "ApproximateEntropy": 1, "Cumsum": 2,
        "NonOverlapping": 148, "RandomExcursion": 8, "RandomExcursionVariant": 18,
        "Serial": 2, "Spectral": 1, "LinearComplexity": 1
    }

    def eval_pass(p, k):
        return 1 if p >= sidak(ALPHA, k) else 0

    fingerprint = {}

    for (bits_label, BS,tests), data in jsons.items():
        fingerprint.setdefault(bits_label, {}).setdefault(BS, {})

        for item in data:
            if not isinstance(item, list) or len(item) != 2:
                continue
            name, tests = item
            bit_comb = name.split("_", 1)[-1] if "_" in name else name
            fp_bitcomb = fingerprint[bits_label][BS].setdefault(bit_comb, {})

            if not isinstance(tests, dict):
                continue

            for test_name, pvals in tests.items():
                if not isinstance(pvals, list) or not pvals:
                    continue
                k = TEST_SUBTEST_COUNT.get(test_name, len(pvals))
                p = float(pmin(pvals))
                fp_bitcomb[test_name] = {"p": round(p, 15), "pass": eval_pass(p, k)}
    return fingerprint


def load_superfingerprints(directory="SuperFingerprints"):
    fps = {}
    for filename in os.listdir(directory):
        if filename.endswith(".json"):
            prng = os.path.splitext(filename)[0]
            with open(os.path.join(directory, filename), "r") as f:
                fps[prng] = flatten_results_super(json.load(f))
    return fps


def flatten_results_super(sf):
    out = {}
    for bits, bs_blocks in sf.items():
        for bs, bit_combs in bs_blocks.items():
            for bit_comb, tests in bit_combs.items():
                for test, obj in tests.items():
                    if isinstance(obj, dict) and "result" in obj:
                        out[(bits, bs, bit_comb, test)] = {
                            "result": int(obj["result"]),
                            "p": None if "p_values" not in obj else (None if obj["p_values"] is None else obj["p_values"])
                        }
    return out


def count_unique_column_vectors(fingerprints):
    prngs = sorted(fingerprints.keys())
    all_keys = sorted({k for fp in fingerprints.values() for k in fp.keys()})

    vectors = {}
    for k in all_keys:
        flags = []
        pvals = []
        bad = False
        for p in prngs:
            if k not in fingerprints[p]:
                bad = True
                break
            r = fingerprints[p][k]["result"]
            if r == 2 or r == 3:
                bad = True
                break
            flags.append(r)
            if r == 0:
                if fingerprints[p][k]["p"] is None:
                    print(p,k)
                    print(fingerprints[p][k]["p"])
                pvals.append(max(fingerprints[p][k]["p"]))
        if bad:
            continue
        vec = tuple(flags)
        vectors[vec] = vectors.get(vec, [])

        if pvals != []:
            vectors[vec].append(np.mean(pvals))
        else:
            vectors[vec].append(1)

    filtered_vectors = {
        vec: vals for vec, vals in vectors.items()
        if min(vals) == 0
    }
    return prngs, filtered_vectors


def score(gs):
    return sum(len(g)**2 for g in gs)

def split(gs, v):
    new = []
    for g in gs:
        ones = {i for i in g if v[i] == 1}
        zeros = g - ones
        if ones and zeros:
            new += [ones, zeros]
        else:
            new.append(g)
    return new

def greedy_single_path(vectors, prng_order):
    N = len(prng_order)

    path = []
    groups = [set(range(N))]

    while not all(len(g) == 1 for g in groups):

        best_v = None
        best_ng = None
        best_score = float("inf")

        for v in vectors:
            ng = split(groups, v)
            s = score(ng)
            if s < best_score:
                best_score = s
                best_v = v
                best_ng = ng

        if best_v is None:
            break

        path.append(best_v)
        groups = best_ng

    return path


def greedy_disjoint_paths(vectors, prng_order, K=1):
    all_used = set()
    all_paths = []

    for _ in range(K):

        available = [v for v in vectors if v not in all_used]

        if not available:
            break

        path = greedy_single_path(available, prng_order)

        if not path:
            break

        all_paths.append(path)

        all_used.update(path)

    return all_paths

def find_min_preprocessing_for_vectors(chosen_vectors,fingerprints):
    TEST_SPEED_ORDER = {
        "Frequency": 1,
        "BlockFrequency": 2,
        "Runs": 3,
        "LongestRun": 4,
        "Serial": 5,
        "ApproximateEntropy": 6,
        "Cumsum": 7,
        "Universal": 8,
        "Rank": 9,
        "NonOverlapping": 10,
        "Overlapping": 11,
        "RandomExcursion": 12,
        "RandomExcursionVariant": 13,
        "LinearComplexity": 14,
        "Spectral": 15
    }

    prngs = sorted(fingerprints.keys())
    all_keys = sorted({k for fp in fingerprints.values() for k in fp.keys()})

    key_vec = {}
    fail_mean = {}

    for k in all_keys:
        vals = []
        skip = False
        for p in prngs:
            obj = fingerprints[p].get(k)
            if not obj or obj["result"] > 1:
                skip = True
                break
            vals.append(obj["result"])
        if skip:
            continue

        vec = tuple(vals)
        key_vec[k] = vec

        fails = []
        for p in prngs:
            obj = fingerprints[p][k]
            if obj["result"] == 0:
                pvals = obj["p"]
                fails.append(max(pvals))
        if fails == []:
            fail_mean[k] = float("inf")
        else:
            fail_mean[k] = float(np.mean(fails))

    results = {}
    for vec in chosen_vectors:
        matches = [k for k, v in key_vec.items() if v == vec]
        if not matches:
            results[vec] = []
            continue

        matches.sort(key=lambda k: (fail_mean[k], k[0], k[1], TEST_SPEED_ORDER.get(k[3], 999)))
        top_matches = matches[:1]
        results[vec] = top_matches

        print("\nVector:", vec)
        for key in top_matches:
            fm = fail_mean[key]
            print(key,fm)
            print(f"  bits={key[0]}, BS={key[1]}, bit_comb={key[2]}, test={key[3]}")

    picked = sum(1 for v in results.values() if v)
    return results




MULTISUBTEST_TESTS = {
    "Serial",
    "RandomExcursion",
    "RandomExcursionVariant",
    "NonOverlapping",
    "Cumsum",
}

MULTISUBTEST_TESTS_MAP = {
    "Serial" : 2,
    "RandomExcursion" : 8,
    "RandomExcursionVariant" : 18,
    "NonOverlapping" : 4,
    "Cumsum" : 2,
    "ALL" : 1,
}

def group_by_preprocessing(results):
    groups = defaultdict(list)

    for vec, keys in results.items():
        if not keys:
            continue

        if isinstance(keys, tuple):
            keys = [keys]

        for key in keys:
            if len(key) != 4:
                continue

            bits, BS, bit_comb, test = key

            if SubtestFlag == 1 and test in MULTISUBTEST_TESTS:
                group_key = (bits, BS, test)   # extra dimension to isolate it
            else:
                group_key = (bits, BS,"ALL")

            groups[group_key].append((bit_comb, test))
    return groups


def merge_fingerprints_majority(fps):
    if not fps:
        return {}

    merged = {}

    for fp in fps:
        for bp in fp:
            merged.setdefault(bp, {})
            for bs in fp[bp]:
                merged[bp].setdefault(bs, {})
                for bc in fp[bp][bs]:
                    merged[bp][bs].setdefault(bc, {})
                    for test in fp[bp][bs][bc]:
                        merged[bp][bs][bc].setdefault(test, {"p": 0.0, "pass": 0})

    for bp in merged:
        for bs in merged[bp]:
            for bc in merged[bp][bs]:
                for test in merged[bp][bs][bc]:

                    votes = []

                    for fp in fps:
                        if (bp in fp and bs in fp[bp] and
                                bc in fp[bp][bs] and test in fp[bp][bs][bc]):
                            votes.append(fp[bp][bs][bc][test]["pass"])

                    if votes:
                        merged_pass = 1 if votes.count(1) > votes.count(0) else 0
                    else:
                        merged_pass = 0

                    merged[bp][bs][bc][test]["pass"] = merged_pass
                    merged[bp][bs][bc][test]["p"] = float(merged_pass)
    return merged


def test_selected_preprocessings(results, prngs,fingerprints, max_runs,bitstreams, bitstream_size):
    grouped = group_by_preprocessing(results)

    for src in prngs:
        print(f"\n=== Testing source: {src} ===")

        if os.path.isdir("Unknown"):
            for f in os.listdir("Unknown"):
                if f.endswith(".json"):
                    os.remove(os.path.join("Unknown", f))
        else:
            os.makedirs("Unknown", exist_ok=True)

        unknown_fingerprints = []
        for runs in range(max_runs):
            jsons = {}
            write_prng_seeds(src)
            for (bits_label, BS, tests), entries in grouped.items():
                bits_file = f"communication_directory/bit_combs_{BS}_{bits_label}.csv"
                tests_file = f"communication_directory/tests_{BS}_{bits_label}.csv"
                print(bits_label,BS)
                with open(bits_file, "w") as f1, open(tests_file, "w") as f2:
                    for bit_comb, test in entries:
                        f1.write(f"{bit_comb}\n")
                        f2.write(f"{test}\n")

                indices = sorted(set(map(int, re.findall(r"\d+", "_".join(b for b, _ in entries)))))
                with open("communication_directory/valid_indices.csv", "w") as f:
                    for idx in indices:
                        f.write(f"{idx}\n")
                cmd = ["./BitPicker_vystup", src, str(bits_label), str(BS), str(bitstreams), str(bitstream_size * MULTISUBTEST_TESTS_MAP[tests]), str(SubtestFlag)]
                subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=False)
                path = os.path.join("Unknown", f"{BS}_Unknown_{bits_label}.json")
                with open(path, "r") as f:
                    jsons[(bits_label, BS, tests)] = json.load(f)

            unknown_fingerprints.append(build_unknown_fingerprint(jsons))

        best, score, allres = identify_prng_in_memory(merge_fingerprints_majority(unknown_fingerprints), fingerprints)
        print(f"[RESULT] {src} → {best} (score={score:.3f})")
        for name, sc in allres:
            print(f"   {name}: {sc:.3f}")
        print("--------------------------------------------------")


def flatten_passes_unknown(fingerprint):
    flat = {}
    for bits, bs_dict in fingerprint.items():
        for bs, bit_combs in bs_dict.items():
            for bit_comb, tests in bit_combs.items():
                for test, vals in tests.items():
                    if isinstance(vals, dict) and "pass" in vals:
                        tuple = (bits,bs,bit_comb,test)
                        flat[tuple] = int(vals["pass"])
    return flat

def compare_pass_fail(unknown_fp, known_fp_super):
    u_flat = flatten_passes_unknown(unknown_fp)
    common = set(u_flat.keys()) & set(known_fp_super.keys())
    if not common:
        return 0.0
    matches = sum(u_flat[k] == known_fp_super[k]["result"] for k in common)
    return matches / len(common)


def identify_prng_in_memory(unknown_fp, super_fps):
    if isinstance(unknown_fp, dict) and "Unknown" in unknown_fp:
        unknown_fp = unknown_fp["Unknown"]
    results = []
    for prng, known in super_fps.items():
        score = compare_pass_fail(unknown_fp, known)
        results.append((prng, score))
    if not results:
        return None, 0.0, []
    results.sort(key=lambda x: x[1], reverse=True)
    return results[0][0], results[0][1], results


if __name__ == "__main__":
    source = input("PRNG source (e.g. Lcg32): ").strip()
    bitstreams = int(input("Number of bitstreams: "))
    bitstream_size = int(input("Bitstream size: "))
    sets = int(input("Number of sets: "))
    runs = int(input("Number of runs: "))
    SubtestFlag = int(input("SubtestFlag (0 or 1): "))

    print("Loading fingerprints and choosing preprocessing vectors")
    fingerprints_dir = "SuperFingerprints"
    fingeprints = load_superfingerprints(fingerprints_dir)
    prng_order, vectors = count_unique_column_vectors(fingeprints)
    chosen_list = greedy_disjoint_paths(vectors, prng_order,sets)
    flat_chosen = [vec for path in chosen_list for vec in path]

    results = find_min_preprocessing_for_vectors(flat_chosen, fingeprints)
    print("Best preprocessings found:")
    for v, k in results.items():
        print(v, "→", k)

    test_selected_preprocessings(results, [source],fingeprints,runs,bitstreams,bitstream_size)
