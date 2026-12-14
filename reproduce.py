"""Verify the released CSVs and reproduce all numerical tables, Python 3.10+."""
import argparse
import csv
import hashlib
import json
import random
import re
from collections import Counter, defaultdict
from math import comb
from pathlib import Path
from statistics import quantiles

ROOT = Path(__file__).resolve().parent
JOURNALS = ("GENETICS", "PLOS Genetics", "Molecular Biology of the Cell")
BARS = {"SD": "sd", "SE": "se", "CI": "ci", "Range": "span"}
SEED, REPEATS = 42, 10_000


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def save(path, records):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(records[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def counts(row):
    """Compute each outcome on a single caption before aggregation."""
    bar, n, kind = row["bar"], row["n_mode"], row["qualifier"]
    require(bar in BARS or bar == "unknown", row["link"])
    require(n in ("exact", "test", "range", "lower", "none", "model"), row["link"])
    require(bool(row["n_value"]) == (n not in ("none", "model")), row["link"])
    require(kind in ("ind", "bio", "tech", "tech+ind", "unspecified"), row["link"])
    named, exact, typed = bar in BARS, n == "exact", kind != "unspecified"
    explicit = kind in ("bio", "tech", "tech+ind")
    single = int(row["mentions"]) == 1
    full = named and exact and typed
    values = dict(eligible=1, named=named, exact=exact, typed=typed, full=full,
                  test=n == "test", relaxed=named and typed and n in ("exact", "test"),
                  sdse_full=full and bar in ("SD", "SE"), single=single,
                  single_full=single and full, bio_tech=explicit, explicit_full=full and explicit)
    for code, key in BARS.items():
        values[key] = bar == code
    for key in ("full", "relaxed", "explicit_full"):
        require(row[key] == str(int(values[key])), f"{row['link']} {key}")
    return Counter({key: int(value) for key, value in values.items()})


def rebuild(cache=None):
    papers = read(ROOT / "data/articles.csv")
    excluded = read(ROOT / "data/excluded.csv")
    figures = read(ROOT / "data/figures.csv")
    for key in ("pmcid", "doi"):
        ids = [p[key].lower() for p in papers + excluded]
        require(len(ids) == len(set(ids)), f"Duplicate {key}")
    require(Counter(p["reason"] for p in excluded) == {"review-article": 1, "brief-report": 2},
            "Unexpected exclusions")
    index = {p["pmcid"]: p for p in papers}
    if cache is not None:
        screening = [{k: p[k] for k in ("journal", "year", "pmcid", "doi", "figures", "eligible")}
                     for p in papers]
        def by_id(items):
            return sorted(items, key=lambda p: p["pmcid"])
        require(by_id(screening) == by_id(read(cache / "screening.csv")), "Screening changed")
        other = read(cache / "excluded.csv")
        for item in other:
            item["reason"] = item["reason"].split(";")[0]
        require(by_id(other) == by_id(excluded), "Exclusions changed")
        from fetch import MATCH
        source = json.loads((cache / "captions.json").read_text(encoding="utf-8"))
        actual = {(pm, fid): (int(re.search(r"\d+", label)[0]), len(MATCH.findall(text)),
                             hashlib.sha256(text.encode("utf-8")).hexdigest())
                  for pm, items in source.items() for label, fid, text in items}
        expected = {(f["pmcid"], f["fig_id"]): (int(f["figure_number"]), int(f["mentions"]),
                                              f["caption_sha256"]) for f in figures}
        require(actual == expected, "Candidate captions changed")
    seen = set()
    totals = defaultdict(Counter)
    for f in figures:
        pm, fid = f["pmcid"], f["fig_id"]
        require(pm in index and fid and (pm, fid) not in seen, f"Invalid key {pm} {fid}")
        seen.add((pm, fid))
        require(all(f[k] == index[pm][k] for k in ("journal", "year", "doi")), pm)
        require(f["link"] == f"https://pmc.ncbi.nlm.nih.gov/articles/{pm}/#{fid}", pm)
        require(re.fullmatch("[0-9a-f]{64}", f["caption_sha256"]), pm)
        require(int(f["mentions"]) >= 1 and int(f["figure_number"]) > 0 and f["note"], pm)
        totals[pm].update(counts(f))
    metrics = list(papers[0])[5:]
    for row in papers:
        pm = row["pmcid"]
        require(row["journal"] in JOURNALS and 2023 <= int(row["year"]) <= 2025, pm)
        row["figures"] = int(row["figures"])
        for key in metrics:
            require(int(row[key]) == totals[pm][key], f"{pm} {key}")
            row[key] = totals[pm][key]
        require(row["eligible"] <= row["figures"], pm)
    return papers


def bootstrap(papers):
    """Resample articles within journals, carrying all their captions together."""
    groups = {j: sorted((p for p in papers if p["journal"] == j and p["eligible"]),
                        key=lambda p: p["doi"]) for j in sorted(JOURNALS)}
    samples = defaultdict(list)
    rng = random.Random(SEED)
    for _ in range(REPEATS):
        total, complete = 0, 0
        for journal, group in groups.items():
            selected = rng.choices(group, k=len(group))
            n = sum(p["eligible"] for p in selected)
            k = sum(p["full"] for p in selected)
            samples[journal].append(100 * k / n)
            total += n
            complete += k
        samples["ALL"].append(100 * complete / total)
    return {j: quantiles(s, n=40, method="inclusive")[::38] for j, s in samples.items()}


def distribution(group):
    """Exact count of allocations preserving the journal total and article sizes."""
    target = sum(p["full"] for p in group)
    states = Counter({(0, 0): 1})
    for p in group:
        n = p["eligible"]
        nxt = Counter()
        for (assigned, mixed), ways in states.items():
            for k in range(min(target - assigned, n) + 1):
                nxt[assigned + k, mixed + int(0 < k < n)] += ways * comb(n, k)
        states = nxt
    freq = {m: w for (k, m), w in states.items() if k == target}
    require(sum(freq.values()) == comb(sum(p["eligible"] for p in group), target), "Bad total")
    return freq


def calculate(papers):
    ci = bootstrap(papers)
    table, order = [], []
    combined = {0: 1}
    for j in (*JOURNALS, "ALL"):
        group = [p for p in papers if j in ("ALL", p["journal"])]
        used = [p for p in group if p["eligible"]]
        more = sorted((p for p in used if p["eligible"] >= 2),
                      key=lambda p: (-p["eligible"], p["doi"]))
        if j != "ALL":
            product = Counter()
            freq = distribution(more)
            for a, wa in combined.items():
                for b, wb in freq.items():
                    product[a + b] += wa * wb
            combined = product
            for p in more:
                order.append(dict(position=len(order) + 1, journal=j, doi=p["doi"],
                                  eligible=p["eligible"], full=p["full"]))
        row = dict(journal=j, articles=len(group), contributing=len(used))
        for key in list(papers[0])[4:]:
            row[key] = sum(p[key] for p in group)
        lo, hi = ci[j]
        row.update(full_pct=100 * row["full"] / row["eligible"], ci_low_pct=lo, ci_high_pct=hi,
                   mean_article_pct=100 * sum(p["full"] / p["eligible"] for p in used) / len(used),
                   relaxed_pct=100 * row["relaxed"] / row["eligible"],
                   explicit_full_pct=100 * row["explicit_full"] / row["eligible"],
                   sdse_full_pct=100 * row["sdse_full"] / (row["sd"] + row["se"]),
                   single_full_pct=100 * row["single_full"] / row["single"],
                   multi_articles=len(more), mixed_articles=sum(0 < p["full"] < p["eligible"] for p in more))
        table.append({k: f"{v:.6f}" if k.endswith("_pct") else v for k, v in row.items()})
    total = sum(combined.values())
    dist = [dict(mixed_articles=m, ways=w, probability=w / total) for m, w in sorted(combined.items())]
    return {"journals.csv": table, "by_article.csv": order, "reference_distribution.csv": dist}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, help="Write calculated tables to a separate directory")
    parser.add_argument("--cache", type=Path, help="Also check results from fetch.py")
    args = parser.parse_args()
    results = calculate(rebuild(args.cache))
    if args.out:
        args.out.mkdir(parents=True, exist_ok=True)
    for name, rows in results.items():
        if args.out:
            save(args.out / name, rows)
        else:
            expected = [{k: str(v) for k, v in row.items()} for row in rows]
            require(read(ROOT / "results" / name) == expected, f"Mismatch in {name}")
    for row in results["journals.csv"]:
        print(f"{row['journal']:31} {row['full']:2}/{row['eligible']:3}  "
              f"{float(row['full_pct']):5.1f}%  "
              f"95% CI {float(row['ci_low_pct']):5.1f} - {float(row['ci_high_pct']):5.1f}%")
    dist = results["reference_distribution.csv"]
    mean = sum(r["mixed_articles"] * r["probability"] for r in dist)
    last = results["journals.csv"][-1]
    print(f"Mixed articles: {last['mixed_articles']}/{last['multi_articles']}, expected {mean:.5f}")
    print("Results saved." if args.out else "All supplied CSV tables verified.")


if __name__ == "__main__":
    main()
