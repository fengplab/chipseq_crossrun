#!/usr/bin/env python3

"""
CenSat primary and secondary classes.

The classification rules are a port of fengplab/chipseq bin/features_to_bed.py at commit aab7787
(PR #6, "feat/censat-secondary-rules"); censat_class(), censat_description(), SecondaryRules,
read_class_map() and write_censat_report() are copied from it unchanged, so both pipelines classify a
CenSat annotation identically. The rule and map files are byte-identical copies of that repository's
assets/censat_secondary_rules.tsv and assets/censat_class_map.tsv.

  primary class     the feature name without its parenthetical description and trailing '_<number>' parts
                    ('gsat_1_1(GSATII)' -> 'gsat'), then mapped with --class-map (raw_class -> primary_class;
                    e.g. merging X/Y twins). Unlisted raw classes keep their own name.
  secondary classes the comma/semicolon-separated entries inside the parentheses ('gsat_1_1(GSATII)' ->
                    'GSATII'; 'censat_Y_13(A,B,C)' -> A, B, C) after the rules in --secondary-rules.

Input (stdin '-' or a file, gzip detected): any BED3+. A CenSat BED6+2 / BigBed written by the chipseq
pipeline carries either the full feature name in column 8 (older versions: classes are derived from it
again) or the primary class in column 7 and the secondary classes in column 8 (newer versions: both are
used as they are).

Outputs (written unsorted; the caller sorts the BED files the same way as every other annotation):
  --out-primary    BED4  chrom start end primary_class            (the file every existing step reads)
  --out-secondary  BED4  chrom start end secondary_class          one row per record and secondary class,
                   so records with several secondary classes overlap each other on purpose, plus one
                   'hor_active' / 'hor_not_active' row per HOR record whose array is named (see hor_activity).
                   The aggregate labels are deliberately NOT in --out-sets: they are a grouping over peaks and
                   motif sites, not a per-bin stratum, and adding them there would make every HOR bin multi-label
                   and so drop it from the binding models' secondary strata.
  --out-sets       TSV   chrom start end primary_class set_id n_secondary members
                   one row per record, never overlapping: for anything that resolves a point (a motif site
                   or a bin midpoint) to exactly one record. set_id 0 = no secondary class.
  --report-prefix  PREFIX.censat_classification.txt and PREFIX.censat_secondary.tsv (as in chipseq), plus
                   PREFIX.hor_activity.tsv: one row per alpha-satellite HOR record with the activity derived from
                   the trailing 'L' of its array name (see hor_activity)

Coordinates are BED throughout (0-based, half-open); nothing here converts them.
"""

import argparse
import gzip
import re
import sys


def open_any(path):
    if path == "-":
        return sys.stdin
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt")
    return open(path, "r")


# --------------------------------------------------------------------------------------------------
# Copied from fengplab/chipseq bin/features_to_bed.py @ aab7787 (do not edit without updating it there)
# --------------------------------------------------------------------------------------------------
def censat_class(name):
    """'hor_1(S1C1/5/19H1L)' -> 'hor'; 'active_hor(S3C1H1L)' -> 'active_hor'; 'hsat2_2' -> 'hsat2'; 'ct_1_1(p_arm)' -> 'ct'."""
    base = re.sub(r"\(.*$", "", name)
    base = re.sub(r"(_\d+)+$", "", base)
    return base if base else name


SECONDARY_OK = re.compile(r"^[A-Za-z0-9_./+\-]+$")
SECONDARY_SEP = re.compile(r"[,;]")
RULE_TYPES = ("replace", "continue", "rename", "regex", "prefix_max_len", "prefix_name", "prefix_exempt")


def censat_description(name):
    """Text inside the name's parentheses (None if there are none) and any parsing artifacts found."""
    i = name.find("(")
    if i < 0:
        return None, (["unbalanced_parentheses"] if ")" in name else [])
    artifacts = []
    j = name.rfind(")")
    if j < i:
        inner = name[i + 1:]
        artifacts.append("unclosed_parenthesis")
    else:
        inner = name[i + 1:j]
        if name[j + 1:].strip():
            artifacts.append("text_after_parenthesis")
    if "(" in inner or ")" in inner:
        artifacts.append("nested_parentheses")
    return inner, artifacts


class SecondaryRules(object):
    """CenSat secondary-class rules (--secondary-rules TSV: rule, primary, from, to[, note]), applied in this order:

    replace         whole entries in the raw description, before splitting ('a,20' -> 'a,b')
    (split)         on ',' and ';'; entries are trimmed
    continue        an entry matching the regex 'from' (e.g. ^[A-Z]$) is a suffix of the entry before it:
                    'S3C1H2-A,B' -> S3C1H2-A, S3C1H2-B ('to' is the joiner, e.g. '-')
    rename / regex  exact entry / full-match regex substitution, in file order; 'to' = NA removes the entry
    prefix_*        entries of at most prefix_max_len characters get the primary's prefix (prefix_name; default:
                    the primary class without _X/_Y), unless listed in prefix_exempt
    Then repeated entries are removed. 'primary' is '*' or comma-separated primary classes (after --class-map)."""

    def __init__(self, path=None):
        self.rules = []          # (index, type, primaries or None, from, to, compiled)
        self.prefix_max = 0
        self.prefix_name = {}
        self.exempt = set()
        self.hits = {}
        if not path:
            return
        with open(path) as fh:
            for n, line in enumerate(fh, 1):
                if not line.strip() or line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 3 or f[0] not in RULE_TYPES:
                    sys.exit("ERROR: {} line {}: expected rule<TAB>primary<TAB>from<TAB>to with rule one of {}".format(
                        path, n, ", ".join(RULE_TYPES)))
                typ, prim, frm = f[0], f[1].strip(), f[2]
                to = f[3] if len(f) > 3 else ""
                prims = None if prim in ("*", "") else set(p.strip() for p in prim.split(","))
                if typ == "prefix_max_len":
                    self.prefix_max = int(frm)
                elif typ == "prefix_name":
                    for p in (prims or []):
                        self.prefix_name[p] = frm
                elif typ == "prefix_exempt":
                    self.exempt.add(frm)
                else:
                    comp = None
                    if typ == "replace":
                        comp = re.compile(r"(^|[,;]\s*)" + re.escape(frm) + r"(?=\s*(?:[,;]|$))")
                    elif typ in ("continue", "regex"):
                        try:
                            comp = re.compile(frm)
                        except re.error as e:
                            sys.exit("ERROR: {} line {}: bad regex '{}': {}".format(path, n, frm, e))
                    if typ in ("rename", "regex") and to == "":
                        sys.exit("ERROR: {} line {}: '{}' needs a 'to' value (NA removes the entry)".format(path, n, typ))
                    self.rules.append((n, typ, prims, frm, to, comp))
                    self.hits[n] = 0

    def describe(self):
        out = [(n, typ, ",".join(sorted(p)) if p else "*", frm, to) for n, typ, p, frm, to, _ in self.rules]
        return out

    def prefix_for(self, primary):
        if primary in self.prefix_name:
            return self.prefix_name[primary]
        return re.sub(r"_[XY]$", "", primary)

    def apply(self, inner, primary):
        """Final secondary classes of one feature, its artifacts, and the rule lines that changed it."""
        artifacts, used = [], set()
        if inner is None:
            return [], artifacts, used

        def scoped(prims):
            return prims is None or primary in prims

        for n, typ, prims, frm, to, comp in self.rules:
            if typ == "replace" and scoped(prims):
                new = comp.sub(lambda m: m.group(1) + to, inner)
                if new != inner:
                    inner = new
                    used.add(n)
        raw = [t.strip() for t in SECONDARY_SEP.split(inner)]
        if any(t == "" for t in raw):
            artifacts.append("empty_entry")
        tokens = [t for t in raw if t]
        # suffix fragments
        for n, typ, prims, frm, to, comp in self.rules:
            if typ != "continue" or not scoped(prims):
                continue
            for i, t in enumerate(tokens):
                if not comp.search(t):
                    continue
                if i == 0:
                    artifacts.append("fragment_without_base")
                    continue
                prev = tokens[i - 1]
                base = prev
                k = prev.rfind(to) if to else -1
                if k > 0 and comp.search(prev[k + len(to):]):
                    base = prev[:k]
                tokens[i] = base + to + t
                used.add(n)
        # renames, in file order
        out = []
        for t in tokens:
            for n, typ, prims, frm, to, comp in self.rules:
                if not scoped(prims) or t is None:
                    continue
                if typ == "rename" and t == frm:
                    t = None if to == "NA" else to
                    used.add(n)
                elif typ == "regex":
                    m = comp.fullmatch(t)
                    if m:
                        new = m.expand(to)
                        t = None if new == "NA" else new
                        used.add(n)
            if t is not None:
                out.append(t)
        # prefixes for very short labels
        final = []
        for t in out:
            if re.match(r"^\d+$", t):
                artifacts.append("numeric_only_entry")
            if self.prefix_max and len(t) <= self.prefix_max and t not in self.exempt:
                t = self.prefix_for(primary) + t
                used.add("prefix")
            if t in final:
                artifacts.append("repeated_entry")
                continue
            final.append(t)
        for t in final:
            if not SECONDARY_OK.match(t):
                artifacts.append("unusual_characters")
                break
        for n in used:
            if n != "prefix":
                self.hits[n] += 1
        return final, artifacts, used


def read_class_map(path):
    """raw_class -> primary_class (TSV; '#' comments)."""
    m = {}
    if not path:
        return m
    with open(path) as fh:
        for n, line in enumerate(fh, 1):
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 2 or not f[0].strip() or not f[1].strip():
                sys.exit("ERROR: {} line {}: expected raw_class<TAB>primary_class".format(path, n))
            if f[0] in m and m[f[0]] != f[1]:
                sys.exit("ERROR: {} maps '{}' twice ({} and {})".format(path, f[0], m[f[0]], f[1]))
            m[f[0].strip()] = f[1].strip()
    return m
# --------------------------------------------------------------------------------------------------
# End of the copied classification rules
# --------------------------------------------------------------------------------------------------


def hor_activity(primary, sec):
    """'hor_active' / 'hor_not_active' for an alpha-satellite HOR record whose array is named, else None.

    CenSat v2.0 had a primary class 'active_hor'; v2.1 dropped it and marks the live (active) array with a
    trailing 'L' on the array name inside the parentheses ('hor_1_1(S1C1H1L)'), which is a secondary class here.
    These two aggregate labels put that distinction back into the censat_secondary feature set, so the enrichment
    computes it against the same shuffled null as every other label instead of it being summed afterwards (a peak
    spanning two live arrays would be counted twice by a sum over labels; count_labels keys on peak x label and
    counts it once here).

    A HOR record with no secondary class at all gets neither label: its array is unnamed, so it cannot be called
    not-active without asserting something the annotation does not say. A record carrying both an 'L' and a non-'L'
    array is counted as active -- a live array is present in it -- and is reported separately, because that case
    has no single answer.

    Scoped to primary classes starting with 'hor' (hor, hor_X, hor_Y after --class-map); 'dhor' and every other
    class are left alone even if a label of theirs ends in L.
    """
    if not sec or not primary.startswith("hor"):
        return None
    return "hor_active" if any(lab.endswith("L") for lab in sec) else "hor_not_active"


def clean_text(text):
    text = str(text).strip().replace("\t", "_").replace(" ", "_")
    return text if text else "NA"


def parse_bed_line(line):
    """chrom, start, end, name, class, family of one BED line, or None. BED: 0-based half-open."""
    if not line.strip() or line.startswith(("#", "track", "browser")):
        return None
    f = line.rstrip("\n").split("\t")
    if len(f) < 3 or not (f[1].isdigit() and f[2].isdigit()):
        return None
    chrom, start, end = f[0], int(f[1]), int(f[2])
    name = f[3] if len(f) > 3 and f[3] else "{}:{}-{}".format(chrom, start, end)
    cls = fam = None
    # BED6+2 from the chipseq pipeline: text in columns 7 and 8
    if len(f) >= 8 and not re.match(r"^-?\d+$", f[6]) and not re.match(r"^-?\d+$", f[7]):
        cls, fam = f[6], f[7]
    # An older CenSat BED6+2 / BigBed has the full feature name in the family column: the name column may have
    # been shortened to 255 characters for bedToBigBed, so classify the family column instead.
    if cls is not None and ("(" in fam or fam == name):
        if "(" in fam:
            name = fam
        cls = fam = None
    return chrom, start, end, name, cls, fam


def main(args=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("input", help="CenSat BED ('-' for stdin; gzip detected)")
    ap.add_argument("--genome", required=True, help="chrom sizes; features on other contigs are dropped")
    ap.add_argument("--alias", help="alias<TAB>canonical table; chromosome names are made canonical")
    ap.add_argument("--class-map", help="raw_class -> primary_class TSV ('' or absent: no mapping)")
    ap.add_argument("--secondary-rules", help="secondary-class rules TSV ('' or absent: no rules)")
    ap.add_argument("--out-primary", required=True)
    ap.add_argument("--out-secondary", required=True)
    ap.add_argument("--out-sets", required=True)
    ap.add_argument("--allow-no-secondary", action="store_true",
                    help="write an empty secondary file instead of failing when no name carries a description")
    ap.add_argument("--report-prefix", help="write PREFIX.censat_classification.txt and PREFIX.censat_secondary.tsv")
    a = ap.parse_args(args)

    ok = {}
    with open(a.genome) as fh:
        for line in fh:
            c, n = line.split("\t")[:2]
            ok[c] = int(n)
    alias = {}
    if a.alias:
        with open(a.alias) as fh:
            for line in fh:
                k, v = line.rstrip("\n").split("\t")[:2]
                alias[k] = v
    class_map = read_class_map(a.class_map or None)
    rules = SecondaryRules(a.secondary_rules or None)

    rows = []            # (chrom, start, end, name, raw_class, primary, [secondary], [artifacts], description)
    kept = dropped = renamed = 0
    unknown = {}
    with open_any(a.input) as fh:
        for line in fh:
            r = parse_bed_line(line)
            if r is None:
                continue
            chrom, start, end, name, cls, fam = r
            if chrom in alias:
                renamed += chrom != alias[chrom]
                chrom = alias[chrom]
            if chrom not in ok:
                unknown[chrom] = unknown.get(chrom, 0) + 1
            if chrom not in ok or end <= start:
                dropped += 1
                continue
            end = min(end, ok[chrom])
            start = max(0, start)
            if end <= start:
                dropped += 1
                continue
            raw_cls = censat_class(name) if cls is None else cls
            primary = class_map.get(raw_cls, raw_cls)
            if fam is None:                      # derive the secondary classes from the name
                desc, artifacts = censat_description(name)
                secondary, more, _ = rules.apply(desc, primary)
                artifacts = list(dict.fromkeys(artifacts + more))
            else:                                # already classified by the chipseq pipeline: keep its classes
                desc = fam
                secondary = [] if fam in ("NA", "") else fam.split(",")
                artifacts = []
            secondary = [clean_text(s) for s in secondary]
            rows.append((chrom, start, end, name, raw_cls, clean_text(primary), secondary, artifacts,
                         "NA" if desc is None else desc))
            kept += 1

    print("[censat_classes] kept {}, renamed chromosome on {}, dropped {}".format(kept, renamed, dropped),
          file=sys.stderr)
    if unknown:
        top = sorted(unknown.items(), key=lambda x: -x[1])[:5]
        print("[censat_classes] features on contigs not in the genome: "
              + ", ".join("{} ({})".format(k, v) for k, v in top), file=sys.stderr)
    if kept == 0:
        sys.exit("[censat_classes] no features left after chromosome matching; names seen: {}. "
                 "Supply a chrom_alias file in config.yaml.".format(", ".join(list(unknown)[:5])))

    # set_id: 0 = no secondary class, then one id per distinct member list (sorted for a stable numbering)
    members = sorted({",".join(r[6]) for r in rows if r[6]})
    set_id = {m: i + 1 for i, m in enumerate(members)}
    with open(a.out_primary, "w") as p, open(a.out_secondary, "w") as s, open(a.out_sets, "w") as t:
        t.write("chrom\tstart\tend\tprimary_class\tset_id\tn_secondary\tmembers\n")
        for chrom, start, end, name, raw, primary, sec, art, desc in rows:
            p.write("{}\t{}\t{}\t{}\n".format(chrom, start, end, primary))
            for lab in sec:
                s.write("{}\t{}\t{}\t{}\n".format(chrom, start, end, lab))
            act = hor_activity(primary, sec)
            if act:
                s.write("{}\t{}\t{}\t{}\n".format(chrom, start, end, act))
            key = ",".join(sec)
            t.write("{}\t{}\t{}\t{}\t{}\t{}\t{}\n".format(chrom, start, end, primary, set_id.get(key, 0),
                                                          len(sec), key if sec else "NA"))
    n_sec_rows = sum(len(r[6]) for r in rows)
    print("[censat_classes] {} primary classes, {} distinct secondary classes, {} secondary-class rows, "
          "{} distinct secondary-class sets; {}/{} records have no secondary class".format(
              len({r[5] for r in rows}), len({x for r in rows for x in r[6]}), n_sec_rows, len(members),
              sum(1 for r in rows if not r[6]), len(rows)), file=sys.stderr)
    hor = [(r, hor_activity(r[5], r[6])) for r in rows if r[5].startswith("hor")]
    both = [r for r, _ in hor if any(l.endswith("L") for l in r[6]) and any(not l.endswith("L") for l in r[6])]
    print("[censat_classes] alpha-satellite HOR records: {} active (a secondary class ends in L), {} not active, "
          "{} with no secondary class (neither label); {} carry both an L and a non-L array".format(
              sum(1 for _, a_ in hor if a_ == "hor_active"), sum(1 for _, a_ in hor if a_ == "hor_not_active"),
              sum(1 for _, a_ in hor if a_ is None), len(both)), file=sys.stderr)
    if a.report_prefix:
        with open(a.report_prefix + ".hor_activity.tsv", "w") as fh:
            fh.write("chrom\tstart\tend\tname\tprimary_class\tactivity\tarrays\tboth_L_and_non_L\n")
            for r, a_ in hor:
                fh.write("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n".format(
                    r[0], r[1], r[2], r[3], r[5], a_ or "unknown", ",".join(r[6]) or "NA",
                    "yes" if r in both else "no"))
    if n_sec_rows == 0 and not a.allow_no_secondary:
        sys.exit("[censat_classes] no secondary classes parsed from any feature name: the annotation's names carry "
                 "no parenthetical description (e.g. 'hsat2_1_1(HSat2A1)'). Check that --censat points at a CenSat "
                 "annotation with descriptive names, or set repeats.secondary_classes: false.")

    if a.report_prefix:
        write_censat_report(a.report_prefix, rows, class_map, rules)


def write_censat_report(prefix, rows, class_map, rules):
    """Readable summary of the CenSat reclassification and secondary-class parsing, plus a long table.

    Copied from fengplab/chipseq bin/features_to_bed.py @ aab7787."""
    from collections import Counter, defaultdict

    n = len(rows)
    with_sec = sum(1 for r in rows if r[6])
    raw_n, raw_bp, raw_to = Counter(), Counter(), {}
    pri_n, pri_bp, pri_with = Counter(), Counter(), Counter()
    sec_n, sec_bp = Counter(), Counter()
    sec_by_pri = defaultdict(Counter)
    pri_by_sec = defaultdict(Counter)
    n_sec_per_feature = Counter()
    artifacts = defaultdict(list)
    for chrom, s, e, name, raw, pri, sec, art, desc in rows:
        bp = e - s
        raw_n[raw] += 1
        raw_bp[raw] += bp
        raw_to[raw] = pri
        pri_n[pri] += 1
        pri_bp[pri] += bp
        n_sec_per_feature[len(sec)] += 1
        if sec:
            pri_with[pri] += 1
        for t in sec:
            sec_n[t] += 1
            sec_bp[t] += bp
            sec_by_pri[pri][t] += 1
            pri_by_sec[t][pri] += 1
        for x in art:
            artifacts[x].append(name)

    def table(header, lines):
        w = [max(len(str(c)) for c in col) for col in zip(header, *lines)] if lines else [len(h) for h in header]
        out = ["  " + "  ".join(str(c).ljust(w[i]) for i, c in enumerate(header))]
        out += ["  " + "  ".join(str(c).ljust(w[i]) for i, c in enumerate(l)) for l in lines]
        return out

    L = []
    L.append("CenSat classification summary")
    L.append("=" * 30)
    L.append("Features on this genome's chromosomes: {}".format(n))
    L.append("With at least one secondary class:    {} ({:.1f}%)".format(with_sec, 100.0 * with_sec / n if n else 0))
    L.append("Without a secondary class:            {}".format(n - with_sec))
    L.append("Distinct primary classes: {}; distinct secondary classes: {}".format(len(pri_n), len(sec_n)))
    L.append("Secondary classes per feature: " + ", ".join("{} -> {} features".format(k, v) for k, v in sorted(n_sec_per_feature.items())))
    L.append("")
    L.append("0. Secondary-class rules (--secondary-rules), in the order applied")
    if rules.rules or rules.prefix_max:
        lines = [(n, typ, prim, frm, to, rules.hits[n]) for n, typ, prim, frm, to in rules.describe()]
        L += table(("line", "rule", "primary", "from", "to", "features_changed"), lines)
        if rules.prefix_max:
            L.append("  prefix: entries of at most {} characters get the primary-class prefix ({}); exempt: {}".format(
                rules.prefix_max, ", ".join("{}={}".format(k, v) for k, v in sorted(rules.prefix_name.items()))
                or "primary class without _X/_Y", ", ".join(sorted(rules.exempt)) or "none"))
        unused = [str(n) for n, typ, prim, frm, to in rules.describe() if rules.hits[n] == 0]
        if unused:
            L.append("  RULES THAT CHANGED NOTHING (check for typos), lines: " + ", ".join(unused))
    else:
        L.append("  none")
    L.append("")
    L.append("1. Reclassification (raw class from the name -> primary class)")
    lines = []
    for raw in sorted(raw_n, key=lambda r: (raw_to[r], r)):
        how = "merged" if raw_to[raw] != raw else ("kept separate (map)" if raw in class_map else "unchanged")
        lines.append((raw, raw_to[raw], how, raw_n[raw], raw_bp[raw]))
    L += table(("raw_class", "primary_class", "action", "features", "bp"), lines)
    unused = sorted(k for k in class_map if k not in raw_n)
    if unused:
        L.append("  Class-map entries not found in this file: " + ", ".join(unused))
    L.append("")
    L.append("2. Primary classes")
    L += table(("primary_class", "features", "bp", "with_secondary", "distinct_secondary"),
               [(p, pri_n[p], pri_bp[p], pri_with[p], len(sec_by_pri[p])) for p in sorted(pri_n)])
    L.append("")
    L.append("3. Secondary classes within each primary class (features)")
    for p in sorted(pri_n):
        if not sec_by_pri[p]:
            L.append("  {}: none".format(p))
            continue
        items = sorted(sec_by_pri[p].items(), key=lambda kv: (-kv[1], kv[0]))
        L.append("  {} ({} distinct): ".format(p, len(items)) + ", ".join("{} ({})".format(t, c) for t, c in items))
    L.append("")
    L.append("4. Secondary classes across primary classes")
    lines = []
    for t in sorted(sec_n, key=lambda t: (-len(pri_by_sec[t]), -sec_n[t], t)):
        lines.append((t, sec_n[t], sec_bp[t], len(pri_by_sec[t]), ",".join(sorted(pri_by_sec[t])), "yes" if t.endswith("L") else ""))
    L += table(("secondary_class", "features", "bp", "n_primary", "primary_classes", "ends_in_L"), lines)
    L.append("  Ending in 'L': {} secondary classes, {} features".format(
        sum(1 for t in sec_n if t.endswith("L")), sum(c for t, c in sec_n.items() if t.endswith("L"))))
    L.append("")
    L.append("5. Possible parsing artifacts")
    checks = [("unclosed_parenthesis", "'(' without a closing ')'"),
              ("unbalanced_parentheses", "')' without an opening '('"),
              ("text_after_parenthesis", "text after the closing ')'"),
              ("nested_parentheses", "parentheses inside the description"),
              ("empty_entry", "empty entry between separators"),
              ("repeated_entry", "the same secondary class twice in one name (after the rules)"),
              ("fragment_without_base", "a 'continue' fragment with no entry before it"),
              ("numeric_only_entry", "an entry that is only digits (after the rules)"),
              ("unusual_characters", "characters other than letters, digits and _ . / + -")]
    for key, desc in checks:
        names = artifacts.get(key, [])
        L.append("  {} ({}): {} features".format(key, desc, len(names)))
        for nm in names[:10]:
            L.append("      " + nm)
        if len(names) > 10:
            L.append("      ... {} more (all in the .censat_secondary.tsv table)".format(len(names) - 10))
    long_tokens = sorted({t for t in sec_n if len(t) > 40}, key=len, reverse=True)
    L.append("  secondary classes longer than 40 characters: {}".format(len(long_tokens)))
    for t in long_tokens[:10]:
        L.append("      " + t)
    singletons = sorted(t for t in sec_n if sec_n[t] == 1)
    L.append("  secondary classes seen on only one feature: {}".format(len(singletons)))
    for t in singletons[:20]:
        L.append("      " + t)
    if len(singletons) > 20:
        L.append("      ... {} more".format(len(singletons) - 20))
    with open(prefix + ".censat_classification.txt", "w") as fh:
        fh.write("\n".join(L) + "\n")
    with open(prefix + ".censat_secondary.tsv", "w") as fh:
        fh.write("chrom\tstart\tend\tname\traw_class\tprimary_class\tsecondary_class\tn_secondary\tartifacts\t"
                 "description\n")
        for chrom, s, e, name, raw, pri, sec, art, desc in rows:
            for t in (sec or ["NA"]):
                fh.write("\t".join(map(str, (chrom, s, e, name, raw, pri, t, len(sec), ",".join(sorted(set(art))) or "NA",
                                              desc))) + "\n")


if __name__ == "__main__":
    sys.exit(main())
