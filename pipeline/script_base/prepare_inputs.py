#!/usr/bin/env python3
"""
prepare_inputs.py - check and correct the format of a SYBR project's input files.

`sybr run` calls it before the pipeline starts (with --from-run), and
`sybr prepare` runs it on its own. It works in three steps:

  1. check every input file present, changing nothing;
  2. show what can be corrected (WOULD FIX) and what can't (ERROR);
  3. if anything can't be corrected: say what to do and stop (exit 1).
     Otherwise ask "Apply these corrections? [y/N]" and apply them only on
     yes (or with --yes); no, or no terminal to ask: stop (exit 2).

  python3 prepare_inputs.py [--project DIR] [--check] [--yes] [--no-backup]

Corrections:
  FASTA      headers made numeric. The number comes from the name (chr7,
             Chr07, 7), from the header text ("chromosome 1", "LG3"),
             from Roman numerals when every name is one (yeast chrI..chrXVI)
             or from chromosome-scale scaffold names (HiC_scaffold_N holding
             >= 1 % of the assembly); names without a number are numbered
             after the highest. Table of old and new headers in
             prepare_inputs/header_maps/<species>.tsv; the renaming is
             applied to every other file naming chromosomes. Header
             descriptions removed, line endings / wrapping normalised,
             .fa.gz decompressed
  tables     only the required columns kept, header/comment/blank rows
             removed, separators normalised, Windows line endings removed,
             chromosome names mapped to the FASTA numbering; rows on
             chromosomes that are not in the FASTA are dropped (counted,
             with the reason: organelle, unplaced scaffold, ...)
  species_info.txt  reference species moved to the first line
  tree.txt   whitespace/newlines removed, missing ';' added
Errors (the user must fix them; never changed automatically):
  mitochondrial/plastid sequences in a FASTA (SyBR analyses nuclear
  chromosomes only), chromosomes mixed with unplaced scaffolds/contigs,
  two headers with the same chromosome number, invalid sequence characters,
  duplicate names, non-numeric coordinates, start >= end, Newick structure,
  tree leaves vs species_info.txt, classification.eba rules, species names
  across files. Files naming the chromosomes of a FASTA that has errors are
  left unchanged until it is fixed (WAITING).

Before a file is changed its current version is moved to
<inputs>/prepare_inputs/original/ (later versions get a .<timestamp>
suffix; --no-backup: none kept). --check only reports.
Exit status: 0 inputs ready, 1 problems that can't be corrected,
2 corrections not applied (declined / no terminal - use --yes).
"""

import argparse
import glob
import gzip
import os
import re
import shutil
import sys
import tempfile
import time

try:
    import yaml
except ImportError:          # the config is still read for the few keys we need
    yaml = None

GREEN, RED, YELLOW, CYAN, BOLD, NC = ("\033[0;32m", "\033[0;31m", "\033[0;33m",
                                      "\033[0;36m", "\033[1m", "\033[0m")
if not sys.stdout.isatty():
    GREEN = RED = YELLOW = CYAN = BOLD = NC = ""

FASTA_EXTS = (".fa", ".fna", ".fasta")
FASTA_WIDTH = 60
VALID_NT = b"ACGTUNRYSWKMBDHVacgtunryswkmbdhv-*."   # IUPAC, gap, stop/unknown
MAX_EXAMPLES = 5
WORK_DIR = "prepare_inputs"                 # inside the inputs folder


# ── small helpers ────────────────────────────────────────────────────────────

def is_int(s):
    return re.fullmatch(r"[+-]?\d+", s) is not None


def to_pos_int(token):
    """'7', 'chr7', 'Chr07' -> 7; anything else -> None."""
    t = token[3:] if token[:3].lower() == "chr" else token
    if t.isdigit() and int(t) > 0:
        return int(t)
    return None


# ── what kind of sequence a FASTA header names ───────────────────────────────
# SyBR analyses nuclear chromosomes only. Organelle genomes must be removed by
# the user, and a genome must not mix chromosomes with unplaced scaffolds.
MITO_NAME = re.compile(r"(chr)?(m|mt|mtdna|mito|mitochondri(on|al)?)", re.I)
PLASTID_NAME = re.compile(r"(chr)?(pt|cp|chloroplast|plastid)|chrc", re.I)
ORGANELLE_DESC = re.compile(r"mitochondri|\bmtDNA\b|chloroplast|plastid|apicoplast", re.I)
SCAFFOLD_NAME = re.compile(r"scaffold|contig|ctg|unplaced|unlocalized|_random$|^chrUn|^Un_|_alt$"
                           r"|_fix$|^N[WT]_\d|^[A-Z]{4,6}\d{8,}(\.\d+)?$", re.I)
SCAFFOLD_DESC = re.compile(r"scaffold|contig|unplaced|unlocalized|alternate locus|patch", re.I)
CHROM_DESC = re.compile(r"\b(?:chromosome|chrom|chr|linkage[ _]group|LG)[\s_:.=-]*0*"
                        r"([1-9]\d*|[XYZW])\b", re.I)


def is_mito_name(token):
    return MITO_NAME.fullmatch(token) is not None


def classify_header(token, header):
    """('organelle'|'scaffold'|'chromosome'|'unknown', number or None, why)."""
    desc = header[len(token):]
    if MITO_NAME.fullmatch(token) or PLASTID_NAME.fullmatch(token) or ORGANELLE_DESC.search(desc):
        return "organelle", None, "organelle genome"
    if SCAFFOLD_NAME.search(token) or SCAFFOLD_DESC.search(desc):
        return "scaffold", None, "unplaced/unlocalized scaffold or contig"
    n = to_pos_int(token)
    if n is not None:
        return "chromosome", n, None
    m = CHROM_DESC.search(desc) or CHROM_DESC.fullmatch(token)
    if m:
        v = m.group(1).upper()
        return "chromosome", (int(v) if v.isdigit() else None), f"'chromosome {v}' in the header"
    return "unknown", None, None


def read_lines(path):
    """Yields (lineno, text) with line endings removed; latin-1 keeps bytes."""
    with open(path, "rb") as fh:
        for n, raw in enumerate(fh, 1):
            yield n, raw.decode("latin-1").rstrip("\r\n")


def file_has_crlf(path, probe=1 << 16):
    with open(path, "rb") as fh:
        return b"\r" in fh.read(probe)


def split_fields(line):
    """Tab-separated if the line has tabs, else whitespace, else commas."""
    if "\t" in line:
        return [f.strip() for f in line.strip().split("\t")], "tab"
    if len(line.split()) > 1:
        return line.split(), "space"
    if "," in line:
        return [f.strip() for f in line.split(",")], "comma"
    return [line.strip()], "tab"


class Report:
    """Collects the outcome per file and prints it."""

    def __init__(self):
        self.entries = []          # (status, label, [lines])
        self.errors = 0
        self.fixed = 0

    def add(self, status, label, lines=()):
        self.entries.append((status, label, list(lines)))
        if status == "ERROR":
            self.errors += 1
        elif status in ("FIXED", "WOULD FIX"):
            self.fixed += 1

    def print(self, out=sys.stdout, color=True):
        mark = {"OK": f"{GREEN}✔ OK{NC}", "FIXED": f"{CYAN}✎ FIXED{NC}",
                "WOULD FIX": f"{CYAN}✎ WOULD FIX{NC}", "WARN": f"{YELLOW}⚠ WARN{NC}",
                "ERROR": f"{RED}✗ ERROR{NC}", "SKIP": "- skipped",
                "WAIT": f"{YELLOW}… WAITING{NC}"}
        for status, label, lines in self.entries:
            m = mark[status] if color else status
            print(f"  {m:<22} {label}", file=out)
            for ln in lines:
                print(f"        {ln}", file=out)


class Examples:
    """Counts problems of one kind and keeps the first few as examples."""

    def __init__(self):
        self.count = 0
        self.items = []

    def add(self, text):
        self.count += 1
        if len(self.items) < MAX_EXAMPLES:
            self.items.append(text)

    def lines(self, title):
        if not self.count:
            return []
        out = [f"{title}: {self.count}"]
        out += [f"  {t}" for t in self.items]
        if self.count > len(self.items):
            out.append(f"  ... and {self.count - len(self.items)} more")
        return out


# ── project / config ─────────────────────────────────────────────────────────

class Project:
    def __init__(self, project, inputs=None, config=None):
        self.dir = os.path.abspath(project)
        self.config_path = config or os.path.join(self.dir, "run_sybr_config.yaml")
        self.cfg = self._load_config()
        base = self.cfg.get("base_input_dir") or "inputs"
        if inputs:
            self.inputs = os.path.abspath(inputs)
        elif os.path.isabs(base):
            self.inputs = base
        else:
            self.inputs = os.path.join(self.dir, base)
        self.reference = str(self.cfg.get("reference_name") or "").strip()
        eba_fmt = self.cfg.get("eba_format") or {}
        self.scaffolds_mode = str(eba_fmt.get("scaffolds_file", "ALL_CHROMOSOMES"))
        self.work = os.path.join(self.inputs, WORK_DIR)

    def _load_config(self):
        if not os.path.isfile(self.config_path):
            return {}
        text = open(self.config_path, encoding="utf-8", errors="replace").read()
        if yaml is not None:
            try:
                return yaml.safe_load(text) or {}
            except yaml.YAMLError:
                pass
        cfg = {}                  # minimal fallback: top-level "key: value"
        for line in text.splitlines():
            m = re.match(r'^(\w+):\s*"?([^"#]*?)"?\s*(#.*)?$', line)
            if m:
                cfg[m.group(1)] = m.group(2)
        return cfg

    def stage(self, name):
        return bool((self.cfg.get("run_stages") or {}).get(name, False))

    def path(self, *parts):
        # projects from older releases spell the folder "Ancestor_seq_recunstruction"
        # (`sybr run` merges it into the new name; until then, look there)
        if parts and parts[0] == "Ancestor_seq_reconstruction":
            new = os.path.join(self.inputs, *parts)
            old = os.path.join(self.inputs, "Ancestor_seq_recunstruction", *parts[1:])
            empty = not os.path.exists(new) or (os.path.isdir(new) and not os.listdir(new))
            if empty and os.path.exists(old):
                return old
        return os.path.join(self.inputs, *parts)

    def rel(self, path):
        return os.path.relpath(path, self.inputs)


class Writer:
    """Writes a corrected file next to the original and swaps it in."""

    def __init__(self, project, check, backup):
        self.p = project
        self.check = check
        self.backup = backup
        # a check writes its trial output outside the inputs folder, which
        # may be read-only (shared data)
        self.tmpdir = tempfile.mkdtemp(prefix="sybr_prepare_") if check else None
        self.ntmp = 0

    def tmp_for(self, path):
        if self.tmpdir:
            self.ntmp += 1
            return os.path.join(self.tmpdir, f"{self.ntmp}_{os.path.basename(path)}")
        return path + ".prepare_tmp"

    def close(self):
        if self.tmpdir:
            shutil.rmtree(self.tmpdir, ignore_errors=True)

    def backup_dest(self, path):
        """original/<file> for the first backup; every later version (e.g. the
        user's own edit after a first run) gets original/<file>.<timestamp>,
        so no version that prepare replaces is ever lost."""
        dest = os.path.join(self.p.work, "original", self.p.rel(path))
        if os.path.exists(dest):
            stamp = time.strftime("%Y%m%d-%H%M%S")
            base, n = f"{dest}.{stamp}", 1
            dest = base
            while os.path.exists(dest):
                n += 1
                dest = f"{base}.{n}"
        os.makedirs(os.path.dirname(dest), exist_ok=True)
        return dest

    def commit(self, path, tmp, new_path=None):
        """Replace path by tmp (keeping the old version in the backup folder)."""
        if self.check:
            if os.path.exists(tmp):
                os.remove(tmp)
            return
        if self.backup and os.path.exists(path):
            shutil.move(path, self.backup_dest(path))
        os.replace(tmp, new_path or path)

    def retire(self, path):
        """Remove a file (moved to the backup folder unless --no-backup)."""
        if self.check:
            return
        if self.backup:
            shutil.move(path, self.backup_dest(path))
        else:
            os.remove(path)

    def discard(self, tmp):
        if os.path.exists(tmp):
            os.remove(tmp)


# ── chromosome names ─────────────────────────────────────────────────────────

class ChromMaps:
    """Per species: every known name of a chromosome -> its number."""

    def __init__(self):
        self.maps = {}            # species -> {name: number}
        self.species = []         # FASTA species, in file order
        self.renumbered = set()   # species whose FASTA was numbered by file order
        self.level = {}           # species -> "chromosome" | "scaffold" | None
        self.failed = set()       # species whose FASTA has errors

    def waiting(self, *species):
        """FASTA species (among those given) that have errors: tables naming
        their chromosomes must wait, or they'd be rewritten with guessed
        numbers that may not match the FASTA once it is fixed."""
        out = set()
        for name in species:
            if not name:
                continue
            low = name.lower()
            for s in self.failed:
                sl = s.lower()
                if sl == low or sl.endswith("_" + low) or low.endswith("_" + sl):
                    out.add(s)
        return sorted(out)

    def add_species(self, species, pairs):
        m = self.maps.setdefault(species, {})
        for name, number in pairs:
            for key in (name, name.lower()):
                m.setdefault(key, number)
            n = to_pos_int(name)
            if n is not None and str(n) == str(number):
                m.setdefault(str(n), number)
        if species not in self.species:
            self.species.append(species)

    def has(self, species):
        return species in self.maps

    def lookup(self, species, token):
        """Returns (number, None) or (None, 'unmapped'|'nonnumeric')."""
        m = self.maps.get(species)
        if m is None:
            n = to_pos_int(token)
            return (n, None) if n is not None else (None, "nonnumeric")
        for key in (token, token.lower()):
            if key in m:
                return m[key], None
        n = to_pos_int(token)
        if n is not None and str(n) in m:
            return m[str(n)], None
        return None, "unmapped"

    def resolve(self, name):
        """Matches a species name used in a file to a FASTA species."""
        if not name:
            return None
        low = name.lower()
        for s in self.species:
            if s.lower() == low:
                return s
        cands = [s for s in self.species
                 if s.lower().endswith("_" + low) or low.endswith("_" + s.lower())]
        return cands[0] if len(cands) == 1 else None


def saved_header_map(project, species):
    """Renaming saved by an earlier run, so files still using the original
    names can be converted later. Returns [(original_name, number)]."""
    f = os.path.join(project.work, "header_maps", species + ".tsv")
    pairs = []
    if os.path.isfile(f):
        for _, line in read_lines(f):
            cols = line.split("\t")       # new_header old_header old_full_header
            if len(cols) < 2 or not cols[0].isdigit():
                continue                  # column titles
            pairs += [(c, int(cols[0])) for c in cols[1:3] if c]
    return pairs


# ── FASTA ────────────────────────────────────────────────────────────────────

def scan_fasta(path):
    """One pass over a FASTA file: records, layout and problems."""
    info = {"records": [], "crlf": False, "blank": 0, "desc": 0, "bom": False,
            "seq_spaces": 0, "no_final_nl": False, "uniform": True,
            "bad": Examples(), "orphan": Examples(), "empty": Examples()}
    width = None
    rec = None
    last_line_len = None       # for the uniform-width check inside a record
    with open(path, "rb") as fh:
        offset = 0
        lineno = 0
        prev = b""
        for raw in fh:
            lineno += 1
            nbytes = len(raw)
            if raw.endswith(b"\r\n"):
                info["crlf"] = True
            line = raw.rstrip(b"\r\n")
            if lineno == 1 and line.startswith(b"\xef\xbb\xbf"):
                info["bom"] = True
                line = line[3:]
            if line.startswith(b">"):
                if rec is not None and rec["length"] == 0:
                    info["empty"].add(f"line {rec['line']}: {rec['header']} has no sequence")
                header = line[1:].decode("latin-1").strip()
                token = header.split()[0] if header.split() else ""
                if len(header.split()) > 1:
                    info["desc"] += 1
                rec = {"header": header, "token": token, "line": lineno, "length": 0,
                       "offset": offset + nbytes, "linebases": None, "linewidth": None}
                info["records"].append(rec)
                last_line_len = None
            elif not line.strip():
                info["blank"] += 1
            else:
                if rec is None:
                    info["orphan"].add(f"line {lineno}: sequence before the first '>' header")
                else:
                    seq = line
                    if b" " in seq or b"\t" in seq:
                        info["seq_spaces"] += 1
                        seq = seq.replace(b" ", b"").replace(b"\t", b"")
                    left = seq.translate(None, VALID_NT)
                    if left:
                        chars = "".join(sorted(set(left.decode("latin-1"))))
                        info["bad"].add(f"line {lineno} ({rec['token']}): {chars!r}")
                    if rec["linebases"] is None:
                        rec["linebases"] = len(line)
                        rec["linewidth"] = nbytes
                        if width is None:
                            width = len(line)
                    # all lines of a record but the last must have the same width
                    if last_line_len is not None and last_line_len != rec["linebases"]:
                        info["uniform"] = False
                    if len(line) > rec["linebases"]:
                        info["uniform"] = False
                    last_line_len = len(line)
                    rec["length"] += len(seq)
            offset += nbytes
            prev = raw
        if prev and not prev.endswith(b"\n"):
            info["no_final_nl"] = True
    if rec is not None and rec["length"] == 0:
        info["empty"].add(f"line {rec['line']}: {rec['header']} has no sequence")
    info["width"] = width or FASTA_WIDTH
    return info


def roman_to_int(s):
    """'XIV' -> 14 for a correctly written Roman numeral 1..3999, else None."""
    vals = {"I": 1, "V": 5, "X": 10, "L": 50, "C": 100, "D": 500, "M": 1000}
    s = s.upper()
    if not s or any(c not in vals for c in s):
        return None
    total = 0
    for i, c in enumerate(s):
        v = vals[c]
        total += -v if i + 1 < len(s) and vals[s[i + 1]] > v else v
    if not 0 < total < 4000:
        return None
    # only the canonical spelling (rejects e.g. 'IIII', 'VX')
    out, n = "", total
    for v, r in ((1000, "M"), (900, "CM"), (500, "D"), (400, "CD"), (100, "C"), (90, "XC"),
                 (50, "L"), (40, "XL"), (10, "X"), (9, "IX"), (5, "V"), (4, "IV"), (1, "I")):
        while n >= v:
            out += r
            n -= v
    return total if out == s else None


ROMAN_NAME = re.compile(r"(?:chr|chromosome|chrom)?[_ ]?([IVXLCDM]+)", re.I)


def roman_numbers(records, kinds):
    """Yeast-style names (chrI..chrXVI): numbers, only when every chromosome
    name of the genome is a Roman numeral and I is among them - otherwise
    chrX is the X chromosome, not 10. Returns {index: number} or {}."""
    cand = [i for i, k in enumerate(kinds) if k[0] in ("chromosome", "unknown")]
    nums = {}
    for i in cand:
        m = ROMAN_NAME.fullmatch(records[i]["token"])
        n = roman_to_int(m.group(1)) if m else None
        if n is None:
            return {}
        nums[i] = n
    return nums if 1 in nums.values() else {}


# Hi-C / chromosome-scale assemblies often name whole chromosomes like this
CHROM_SCALE_NAME = re.compile(r"(?:HiC_scaffold|Super[-_]?scaffold|SUPER)_0*([1-9]\d*)", re.I)
CHROM_SCALE_FRACTION = 0.01     # of the assembly length


def chromosome_scale(records, kinds):
    """Sequences named like HiC_scaffold_N / Super-Scaffold_N that hold at
    least 1 % of the assembly are whole chromosomes: {index: N}."""
    total = sum(r["length"] for r in records) or 1
    out = {}
    for i, (r, k) in enumerate(zip(records, kinds)):
        m = CHROM_SCALE_NAME.fullmatch(r["token"])
        if k[0] == "scaffold" and m and r["length"] >= CHROM_SCALE_FRACTION * total:
            out[i] = int(m.group(1))
    return out


def check_sequence_kinds(records, species):
    """Errors for organelle genomes and chromosome/scaffold mixtures; also
    returns the chromosome number found anywhere in each header (or None)."""
    kinds = [classify_header(r["token"], r["header"]) for r in records]
    for i, n in roman_numbers(records, kinds).items():
        kinds[i] = ("chromosome", n, "Roman numeral chromosome name")
    for i, n in chromosome_scale(records, kinds).items():
        kinds[i] = ("chromosome", n, f"chromosome-scale scaffold (>= {CHROM_SCALE_FRACTION:.0%} "
                                     f"of the assembly)")
    errors = []
    org = [(r, k) for r, k in zip(records, kinds) if k[0] == "organelle"]
    if org:
        errors.append(f"{len(org)} organelle (mitochondrial/plastid) sequence(s) - SyBR analyses "
                      f"nuclear chromosomes only; delete them from fasta/{species}.fa and run again:")
        errors += [f"  line {r['line']}: >{r['header'][:70]}" for r, _ in org[:MAX_EXAMPLES]]
        errors.append(f"  e.g.  seqkit grep -v -n -r -p '^({'|'.join(re.escape(r['token']) for r, _ in org[:MAX_EXAMPLES])})( |$)' "
                      f"{species}.fa > tmp.fa && mv tmp.fa {species}.fa")
    chroms = [r for r, k in zip(records, kinds) if k[0] == "chromosome"]
    scafs = [r for r, k in zip(records, kinds) if k[0] == "scaffold"]
    if chroms and scafs:
        errors.append(f"chromosomes and scaffolds are mixed: {len(chroms)} chromosome(s) and "
                      f"{len(scafs)} unplaced/unlocalized scaffold(s) or contig(s). Remove the "
                      f"scaffolds from fasta/{species}.fa (a chromosome-level analysis), or use only "
                      f"scaffolds and set column 3 of species_info.txt to 0. Scaffolds, e.g.:")
        errors += [f"  line {r['line']}: >{r['header'][:70]}" for r in scafs[:MAX_EXAMPLES]]
    level = "chromosome" if chroms and not scafs else "scaffold" if scafs and not chroms else None
    return errors, [k[1] for k in kinds], [k[2] for k in kinds], level


def plan_headers(tokens, header_nums=None, header_why=None):
    """New numeric names for the given header tokens (or an error)."""
    if len(set(tokens)) != len(tokens):
        dups = sorted({t for t in tokens if tokens.count(t) > 1})[:MAX_EXAMPLES]
        return None, None, f"duplicate sequence names: {', '.join(dups)}"
    if all(t.isdigit() and str(int(t)) == t and int(t) > 0 for t in tokens):
        return list(tokens), None, None
    nums = [to_pos_int(t) for t in tokens]
    if all(n is not None for n in nums) and len(set(nums)) == len(nums):
        return [str(n) for n in nums], "removed 'chr' prefix / leading zeros from names", None
    if header_why and any(header_why):
        # number taken from elsewhere in the header, e.g.
        # ">NC_000001.11 Homo sapiens chromosome 1, GRCh38" -> 1
        nums = [n if n is not None else h for n, h in zip(nums, header_nums)]
        got = [n for n in nums if n is not None]
        if len(set(got)) != len(got):
            dup = sorted({n for n in got if got.count(n) > 1})[:MAX_EXAMPLES]
            return None, None, (f"two or more headers name the same chromosome number "
                                f"({', '.join(map(str, dup))}) - remove duplicate or haplotype copies")
        if all(n is not None for n in nums):
            how = sorted({w for w in header_why if w})
            return [str(n) for n in nums], \
                f"numbered sequences by the chromosome number in their name/header ({'; '.join(how)})", None
    numbered = [n for n in nums if n is not None]
    if numbered and len(set(numbered)) == len(numbered):
        # keep chr<N> numbers so bare numbers in other files stay right;
        # names without a number (chrM, chrX, scaffolds) go after the highest
        nxt = max(numbered) + 1
        new, extra = [], []
        for t, n in zip(tokens, nums):
            if n is None:
                new.append(str(nxt)); extra.append(f"{t} -> {nxt}"); nxt += 1
            else:
                new.append(str(n))
        shown = ", ".join(extra[:MAX_EXAMPLES]) + (" ..." if len(extra) > MAX_EXAMPLES else "")
        return new, (f"kept the chromosome numbers of {len(numbered)} sequences; numbered the "
                     f"{len(extra)} others after them: {shown}"), None
    return [str(i) for i in range(1, len(tokens) + 1)], \
        f"renamed {len(tokens)} sequences to numbers 1..{len(tokens)} (in file order)", None


def write_fasta(src, dst, new_names, width):
    """Rewrites a FASTA with the new names and a fixed line width."""
    names = iter(new_names)
    buf = bytearray()
    started = False

    def flush(out, final=False):
        cut = len(buf) if final else len(buf) - len(buf) % width
        for i in range(0, cut, width):
            out.write(bytes(buf[i:i + width]) + b"\n")
        del buf[:cut]

    with open(src, "rb") as fh, open(dst, "wb") as out:
        for raw in fh:
            line = raw.rstrip(b"\r\n")
            if line.startswith(b"\xef\xbb\xbf"):
                line = line[3:]
            if line.startswith(b">"):
                if started:
                    flush(out, final=True)
                out.write(f">{next(names)}\n".encode())
                started = True
            elif line.strip() and started:
                buf.extend(line.replace(b" ", b"").replace(b"\t", b""))
                if len(buf) >= width * 1024:
                    flush(out)
        if started:
            flush(out, final=True)


def prepare_fasta_dir(p, w, maps, rep):
    fdir = p.path("fasta")
    if not os.path.isdir(fdir):
        return
    # compressed genomes first: SYBR reads plain FASTA
    for gz in sorted(glob.glob(os.path.join(fdir, "*.gz"))):
        stem = os.path.basename(gz)[:-3]
        if not stem.endswith(FASTA_EXTS):
            continue
        target = os.path.join(fdir, stem)
        if os.path.exists(target):
            rep.add("WARN", p.rel(gz), [f"{stem} exists too - the .gz copy is ignored"])
            continue
        if w.check:
            rep.add("WOULD FIX", p.rel(gz), [f"would decompress to {stem}"])
            continue
        tmp = w.tmp_for(target)
        with gzip.open(gz, "rb") as fi, open(tmp, "wb") as fo:
            shutil.copyfileobj(fi, fo, 1 << 20)
        os.replace(tmp, target)
        w.retire(gz)
        rep.add("FIXED", p.rel(gz), [f"decompressed to {stem}"])

    files = sorted(f for f in glob.glob(os.path.join(fdir, "*")) if f.endswith(FASTA_EXTS))
    if not files:
        need = [st for st in ("run_satsuma_alignment", "run_lastz_alignment",
                              "chainNet_generation", "Ancestor_seq_reconstruction") if p.stage(st)]
        if need:
            rep.add("ERROR", "fasta/", [f"no FASTA files (.fa, .fna, .fasta) found - needed by "
                                        f"{', '.join(need)}"])
        else:
            rep.add("SKIP", "fasta/", ["no FASTA files (not needed by the active stages)"])
        return
    stems = [os.path.splitext(os.path.basename(f))[0] for f in files]
    if p.reference and p.reference not in stems:
        rep.add("ERROR", "fasta/", [f"reference '{p.reference}' (reference_name in the config) "
                                    f"has no FASTA: expected fasta/{p.reference}.fa"])
    for f in files:
        prepare_fasta(p, w, maps, rep, f)


def prepare_fasta(p, w, maps, rep, path):
    species = os.path.splitext(os.path.basename(path))[0]
    label = p.rel(path)
    info = scan_fasta(path)
    errors = []
    errors += info["bad"].lines("invalid sequence characters (lines)")
    errors += info["orphan"].lines("sequence lines without a header")
    errors += info["empty"].lines("records without sequence")
    if not info["records"]:
        errors.append("no '>' headers - not a FASTA file")
    if re.search(r"[^A-Za-z0-9_.-]", species):
        errors.append(f"file name '{species}' should contain only letters, digits, '_', '.', '-' "
                      f"(it becomes the species name)")
    tokens = [r["token"] for r in info["records"]]
    kind_err, header_nums, header_why, level = check_sequence_kinds(info["records"], species)
    errors += kind_err
    maps.level[species] = level
    new_names, rename_note, name_err = (plan_headers(tokens, header_nums, header_why)
                                        if tokens else (None, None, None))
    if name_err:
        errors.append(name_err)
    if errors:
        maps.failed.add(species)
        rep.add("ERROR", label, errors)
        return

    fixes = []
    if rename_note:
        fixes.append(rename_note)
    if info["desc"]:
        fixes.append(f"removed descriptions from {info['desc']} header(s) (text after the name)")
    if info["crlf"]:
        fixes.append("converted Windows line endings")
    if info["bom"]:
        fixes.append("removed byte-order mark")
    if info["blank"]:
        fixes.append(f"removed {info['blank']} blank line(s)")
    if info["seq_spaces"]:
        fixes.append(f"removed spaces inside {info['seq_spaces']} sequence line(s)")
    if not info["uniform"]:
        fixes.append(f"re-wrapped sequence lines to a fixed width ({FASTA_WIDTH})")
    if info["no_final_nl"]:
        fixes.append("added the missing final newline")
    rewrite = bool(fixes)

    # current names first; an earlier run's renaming only fills in the rest
    maps.add_species(species, list(zip(tokens, [int(n) for n in new_names])))
    if rename_note:
        maps.add_species(species, [(r["header"], int(n)) for r, n in zip(info["records"], new_names)])
        if rename_note.startswith("renamed "):
            maps.renumbered.add(species)
    else:
        maps.add_species(species, saved_header_map(p, species))

    if rewrite and not w.check:
        width = info["width"] if info["uniform"] and not info["crlf"] else FASTA_WIDTH
        tmp = w.tmp_for(path)
        write_fasta(path, tmp, new_names, width)
        w.commit(path, tmp)
        # an index made for the old file would no longer match it
        fai = path + ".fai"
        if os.path.isfile(fai):
            w.retire(fai)
            fixes.append(f"removed the outdated index {os.path.basename(fai)}")
    if rename_note:
        mp = os.path.join(p.work, "header_maps", species + ".tsv")
        if not w.check:
            os.makedirs(os.path.dirname(mp), exist_ok=True)
            with open(mp, "w") as fh:
                fh.write("new_header\told_header\told_full_header\n")
                for r, n in zip(info["records"], new_names):
                    fh.write(f"{n}\t{r['token']}\t{r['header']}\n")
        fixes.append(f"old -> new header table: {p.rel(mp)}")
    if fixes:
        rep.add("WOULD FIX" if w.check else "FIXED", label, fixes)
    else:
        rep.add("OK", label, [f"{len(tokens)} sequences, numeric headers"])


# ── tables ───────────────────────────────────────────────────────────────────

def prepare_table(p, w, rep, path, ncols, out_sep, convert, what, numeric=True):
    """
    Generic fixer for line-based tables.
    convert(fields, lineno) -> ("ok", out_fields) | ("drop", reason) |
                               ("header", None) | ("error", message)
    Rows with more than ncols fields are cut to the first ncols when the
    converter accepts them; "drop" rows (e.g. chromosomes not in the FASTA)
    are removed as long as some rows are kept.
    """
    label = p.rel(path)
    tmp = w.tmp_for(path)
    crlf = file_has_crlf(path)
    seps = set()
    dropped = {"comment": 0, "blank": 0, "header": 0}
    drop_reasons = {}
    drop_ex = Examples()
    errs = Examples()
    cut = 0
    kept = 0
    seen_data = False
    changed = crlf
    with open(tmp, "w", newline="\n") as out:
        for lineno, line in read_lines(path):
            if lineno == 1 and line.startswith("\xef\xbb\xbf"):
                line = line[3:]
                changed = True
            if not line.strip():
                dropped["blank"] += 1
                changed = True
                continue
            if line.lstrip().startswith("#"):
                dropped["comment"] += 1
                changed = True
                continue
            fields, sep = split_fields(line)
            # in a table with coordinates, a first row without any number is
            # a column header
            if numeric and not seen_data and not any(is_int(x) for x in fields):
                dropped["header"] += 1
                changed = True
                continue
            # the converter sees at most ncols fields (short rows as they are)
            status, val = convert(fields[:ncols], lineno)
            if status == "error":
                errs.add(f"line {lineno}: {val}")
                continue
            seen_data = True
            if status == "drop":
                drop_reasons[val] = drop_reasons.get(val, 0) + 1
                drop_ex.add(f"line {lineno}: {line[:80]!r}")
                changed = True
                continue
            if len(fields) > ncols:
                cut += 1
            seps.add(sep)
            text = out_sep.join(val)
            if text != line:
                changed = True
            out.write(text + "\n")
            kept += 1

    problems = errs.lines("rows that cannot be corrected")
    if kept == 0 and not problems:
        if drop_reasons:
            problems = [f"none of the rows could be used: {r} ({n} rows)" for r, n in drop_reasons.items()]
            problems += drop_ex.lines("examples")
        else:
            problems = ["no data rows"]
    if problems:
        w.discard(tmp)
        rep.add("ERROR", label, [what] + problems)
        return False
    if not changed:
        w.discard(tmp)
        rep.add("OK", label, [f"{kept} rows"])
        return True
    fixes = []
    if cut:
        fixes.append(f"kept the first {ncols} columns ({cut} rows had more)")
    if dropped["header"]:
        fixes.append(f"removed {dropped['header']} header row(s)")
    if dropped["comment"]:
        fixes.append(f"removed {dropped['comment']} comment line(s)")
    if dropped["blank"]:
        fixes.append(f"removed {dropped['blank']} blank line(s)")
    if crlf:
        fixes.append("converted Windows line endings")
    want = "tab" if out_sep == "\t" else "space"
    if seps - {want}:
        fixes.append(f"separator changed to {'tabs' if want == 'tab' else 'single spaces'}")
    for reason, n in drop_reasons.items():
        fixes.append(f"removed {n} row(s): {reason}")
    fixes += drop_ex.lines("  removed rows, e.g.") if drop_reasons else []
    if not fixes:
        fixes.append("normalised spacing / chromosome names")
    w.commit(path, tmp)
    rep.add("WOULD FIX" if w.check else "FIXED", label, [f"{kept} rows kept"] + fixes)
    return True


def chrom(maps, species, token, what):
    """Converter helper: chromosome token -> ('ok', number) / ('drop'|'error', msg)."""
    n, why = maps.lookup(species, token)
    if n is not None:
        return "ok", n
    if why == "unmapped":
        # already a number but not in the FASTA (e.g. a chromosome left out
        # of it): harmless, keep it; only names that can't be numbered go
        n = to_pos_int(token)
        if n is not None and species in maps.renumbered:
            # the FASTA's numbers were assigned by file order, so this bare
            # number can't be trusted to mean the same sequence any more
            return "error", (f"{what} '{token}' is a bare number, but the sequences of "
                             f"fasta/{species}.fa were renumbered by file order - use the "
                             f"original sequence names here (see prepare_inputs/header_maps/"
                             f"{species}.tsv)")
        if n is not None:
            return "ok", n
        if is_mito_name(token) or PLASTID_NAME.fullmatch(token):
            return "drop", f"{what} is an organelle genome ({token}), not analysed by SyBR"
        if SCAFFOLD_NAME.search(token):
            return "drop", f"{what} is an unplaced scaffold/contig not in {species}.fa"
        return "drop", f"{what} not in {species}.fa (name can't be numbered)"
    return "error", (f"{what} '{token}' is not a number (add fasta/{species}.fa "
                     f"so it can be numbered)")


def coords(a, b, lineno, names=("start", "end"), allow_equal=False):
    if not (is_int(a) and is_int(b)):
        return f"{names[0]}/{names[1]} must be whole numbers, got '{a}', '{b}'"
    s, e = int(a), int(b)
    if s < 0:
        return f"{names[0]} must be >= 0, got {s}"
    if e < s or (e == s and not allow_equal):
        return f"{names[1]} ({e}) must be greater than {names[0]} ({s})"
    return None


def wait_for_fasta(p, rep, maps, label, *species):
    """True (and reported) if the file must wait for a FASTA with errors."""
    bad = maps.waiting(*species)
    if bad:
        rep.add("WAIT", label, [f"waiting for fasta/{s}.fa (fix its errors first) - left unchanged"
                                for s in bad])
    return bool(bad)


def prepare_satsuma(p, w, maps, rep):
    d = p.path("synteny_processing", "Satsuma_alignments")
    if not os.path.isdir(d):
        return
    files = sorted(glob.glob(os.path.join(d, "*.txt")))
    if not files:
        if p.stage("run_satsuma_alignment"):
            rep.add("SKIP", p.rel(d), ["none needed - run_satsuma_alignment computes them"])
            return
        rep.add("WARN", p.rel(d), ["no .txt alignment files"])
    ref = p.reference
    for f in files:
        species = os.path.splitext(os.path.basename(f))[0]
        query = maps.resolve(species) or species
        if species != ref and wait_for_fasta(p, rep, maps, p.rel(f), ref, query):
            continue
        if maps.species and not maps.has(query):
            rep.add("WARN", p.rel(f), [f"no usable fasta/{species}.fa (missing or with errors) - "
                                       f"chromosome names can't be checked against it "
                                       f"(the file name must be the query species)"])
        if species == ref:
            rep.add("ERROR", p.rel(f), [f"named after the reference '{ref}' - Satsuma files must be "
                                        f"named after the query species (<query>.txt)"])
            continue

        def conv(c, lineno, query=query):
            if len(c) < 8:
                return "error", f"expected 8 columns, got {len(c)}"
            st, r = chrom(maps, ref, c[0], "reference chromosome")
            if st != "ok":
                return st, r
            st, q = chrom(maps, query, c[3], "query chromosome")
            if st != "ok":
                return st, q
            for a, b, nm in ((c[1], c[2], ("reference start", "reference end")),
                             (c[4], c[5], ("query start", "query end"))):
                e = coords(a, b, lineno, nm)
                if e:
                    return "error", e
            try:
                ident = float(c[6])
            except ValueError:
                return "error", f"identity (column 7) must be a number, got '{c[6]}'"
            if not 0.0 <= ident <= 1.0:
                return "error", f"identity (column 7) must be between 0 and 1, got {c[6]}"
            if c[7] not in ("+", "-"):
                return "error", f"strand (column 8) must be + or -, got '{c[7]}'"
            return "ok", [str(r), c[1], c[2], str(q), c[4], c[5], c[6], c[7]]

        prepare_table(p, w, rep, f, 8, "\t", conv,
                      "format: ref_chr ref_start ref_end query_chr query_start query_end identity(0-1) strand")


def prepare_lengths(p, w, maps, rep):
    f = p.path("synteny_processing", "all_sequence_lengths.txt")
    if not os.path.isfile(f):
        return

    def conv(c, lineno):
        if len(c) < 3:
            return "error", f"expected 3 columns, got {len(c)}"
        # reference rows carry the window (Genus_sps1:100k), the others just the species
        m = re.fullmatch(r"([^:\s]+)(:\d+k)?", c[2])
        if not m:
            return "error", (f"column 3 must be <species> or <species>:<window>k "
                             f"(e.g. Genus_sps1:100k), got '{c[2]}'")
        species = maps.resolve(m.group(1)) or m.group(1)
        st, n = chrom(maps, species, c[0], "chromosome")
        if st != "ok":
            return st, n
        if not is_int(c[1]) or int(c[1]) <= 0:
            return "error", f"length (column 2) must be a positive whole number, got '{c[1]}'"
        return "ok", [str(n), c[1], c[2]]

    if wait_for_fasta(p, rep, maps, p.rel(f), *maps.failed):
        return
    prepare_table(p, w, rep, f, 3, "\t", conv, "format: chromosome length species[:<window>k] "
                  "(or delete the file - SYBR then generates it from the FASTA files)")


def prepare_annotation(p, w, maps, rep):
    f = p.path("enrichment_analysis", "protein_annotation.tsv")
    if not os.path.isfile(f):
        return
    ref = p.reference

    def conv(c, lineno):
        # 4 columns "chrom start end id": the chromosome number is added from chrom
        if len(c) == 4:
            st, n = chrom(maps, ref, c[0], "chromosome")
            if st != "ok":
                return st, n
            e = coords(c[1], c[2], lineno)
            if e:
                return "error", e
            return "ok", [c[0], c[1], c[2], str(n), c[3]]
        if len(c) < 5:
            return "error", f"expected 5 columns, got {len(c)}"
        e = coords(c[1], c[2], lineno)
        if e:
            return "error", e
        st, n = chrom(maps, ref, c[3], "chromosome (column 4)")
        if st == "error" and maps.has(ref):
            st2, n2 = chrom(maps, ref, c[0], "chromosome")   # column 1 may name it
            if st2 == "ok":
                st, n = st2, n2
        if st != "ok":
            return st, n
        if not c[0] or not c[4]:
            return "error", "columns 1 (sequence ID) and 5 (gene/protein ID) must not be empty"
        return "ok", [c[0], c[1], c[2], str(n), c[4]]

    if wait_for_fasta(p, rep, maps, p.rel(f), ref):
        return
    prepare_table(p, w, rep, f, 5, "\t", conv,
                  f"format: sequence_id start end chromosome_number gene_id (reference: {ref})")


def prepare_hgt(p, w, maps, rep):
    f = p.path("HGTs", "hgt.txt")
    if not os.path.isfile(f):
        return
    ref = p.reference

    def conv(c, lineno):
        if len(c) < 4:
            return "error", f"expected 4 columns, got {len(c)}"
        st, n = chrom(maps, ref, c[0], "chromosome")
        if st != "ok":
            return st, n
        e = coords(c[1], c[2], lineno)
        if e:
            return "error", e
        return "ok", [f"chr{n}", c[1], c[2], c[3]]

    if wait_for_fasta(p, rep, maps, p.rel(f), ref):
        return
    prepare_table(p, w, rep, f, 4, "\t", conv, f"format: chromosome start end gene (reference: {ref})")


def known_species(p, maps):
    names = set(maps.species)
    d = p.path("synteny_processing", "Satsuma_alignments")
    names |= {os.path.splitext(os.path.basename(f))[0] for f in glob.glob(os.path.join(d, "*.txt"))}
    if p.reference:
        names.add(p.reference)
    return names


def prepare_scaffolds(p, w, maps, rep):
    f = p.path("synteny_processing", "Scaffolds.txt")
    if not os.path.isfile(f):
        return
    if p.scaffolds_mode == "ALL_CHROMOSOMES":
        rep.add("SKIP", p.rel(f), ["not used: eba_format.scaffolds_file is ALL_CHROMOSOMES"])
        return
    known = {s.lower(): s for s in known_species(p, maps)}

    def conv(c, lineno):
        name = c[0]
        if known and name.lower() not in known:
            return "error", f"'{name}' is not a species of this project ({', '.join(sorted(known.values()))})"
        return "ok", [known.get(name.lower(), name)]

    prepare_table(p, w, rep, f, 1, "\t", conv, "format: one species name per line", numeric=False)


def prepare_classification(p, w, maps, rep):
    f = p.path("eba_analysis", "classification.eba")
    if not os.path.isfile(f):
        return
    label = p.rel(f)
    known = {s.lower() for s in known_species(p, maps)}
    out, errs, fixes = [], Examples(), []
    groups = []
    changed = file_has_crlf(f)
    if changed:
        fixes.append("converted Windows line endings")
    for lineno, line in read_lines(f):
        s = line.strip()
        if not s or s.startswith("#"):
            out.append(s)
            changed |= s != line
            continue
        if "=" not in s:
            errs.add(f"line {lineno}: expected <group>=<species>,<species>,... got {s!r}")
            continue
        g, _, members = s.partition("=")
        g = g.strip()
        names = [m.strip() for m in members.split(",") if m.strip()]
        if not g:
            errs.add(f"line {lineno}: group name before '=' is empty")
            continue
        if g.lower() == "lineage":
            if names:
                errs.add(f"line {lineno}: the 'lineage=' line must have nothing after '='")
            new = "lineage="
        else:
            for n in names:
                if known and n.lower() not in known:
                    errs.add(f"line {lineno}: species '{n}' is not in this project")
            new = f"{g}={','.join(names)}"
        groups.append(g.lower())
        if new != line:
            changed = True
        out.append(new)
    if "lineage" not in groups:
        errs.add("missing the 'lineage=' line")
    if p.reference and p.reference.lower() not in groups:
        errs.add(f"no group named after the reference '{p.reference}' "
                 f"(e.g. {p.reference}=<species>,<species>)")
    if errs.count:
        rep.add("ERROR", label, errs.lines("problems"))
        return
    if not changed:
        rep.add("OK", label, [f"{len(groups)} groups"])
        return
    fixes.append("removed extra spaces")
    tmp = w.tmp_for(f)
    with open(tmp, "w", newline="\n") as fh:
        fh.write("\n".join(out).strip("\n") + "\n")
    w.commit(f, tmp)
    rep.add("WOULD FIX" if w.check else "FIXED", label, fixes)


# ── ancestral reconstruction inputs ──────────────────────────────────────────

def parse_newick(s):
    """Small Newick parser -> nested dicts (name, length, children)."""
    pos = 0

    def node():
        nonlocal pos
        children = []
        if pos < len(s) and s[pos] == "(":
            pos += 1
            children.append(node())
            while pos < len(s) and s[pos] == ",":
                pos += 1
                children.append(node())
            if pos >= len(s) or s[pos] != ")":
                raise ValueError(f"expected ')' at position {pos + 1}")
            pos += 1
        start = pos
        while pos < len(s) and s[pos] not in ":,();":
            pos += 1
        name = s[start:pos]
        length = None
        if pos < len(s) and s[pos] == ":":
            pos += 1
            start = pos
            while pos < len(s) and s[pos] not in ",();":
                pos += 1
            length = s[start:pos]
        return {"name": name, "length": length, "children": children}

    tree = node()
    if pos >= len(s) or s[pos] != ";":
        raise ValueError(f"unexpected text at position {pos + 1}: {s[pos:pos + 20]!r}")
    return tree


def walk(tree, root=True):
    yield tree, root
    for c in tree["children"]:
        yield from walk(c, False)


def read_species_info(path):
    rows = []
    for lineno, line in read_lines(path):
        if line.strip() and not line.strip().startswith("#"):
            rows.append((lineno, line.split()))
    return rows


def prepare_species_info(p, w, rep, maps=None):
    f = p.path("Ancestor_seq_reconstruction", "species_info.txt")
    if not os.path.isfile(f):
        return None
    label = p.rel(f)
    errs = Examples()
    data = []
    header = 0
    cut = 0
    for lineno, cols in read_species_info(f):
        if len(cols) < 3:
            errs.add(f"line {lineno}: expected 3 columns (name role assembly), got {len(cols)}")
            continue
        if not data and not is_int(cols[1]):
            header += 1
            continue
        if len(cols) > 3:
            cut += 1
        name, role, asm = cols[:3]
        if role not in ("0", "1", "2"):
            errs.add(f"line {lineno}: column 2 must be 0 (reference), 1 (ingroup) or 2 (outgroup), got '{role}'")
        if asm not in ("0", "1"):
            errs.add(f"line {lineno}: column 3 must be 1 (chromosome assembly) or 0 (scaffolds), got '{asm}'")
        data.append((name, role, asm))
    names = [d[0] for d in data]
    dups = sorted({n for n in names if names.count(n) > 1})
    if dups:
        errs.add(f"duplicate species: {', '.join(dups)}")
    refs = [d for d in data if d[1] == "0"]
    if data and len(refs) != 1:
        errs.add(f"exactly one species must have role 0 (reference), found {len(refs)}")
    level_warn = []
    for name, role, asm in data:
        sp = maps.resolve(name) if maps else None
        lvl = maps.level.get(sp) if sp else None
        if lvl == "scaffold" and asm == "1":
            level_warn.append(f"'{name}': column 3 says chromosome assembly (1) but the headers "
                              f"of fasta/{sp}.fa look like scaffolds/contigs - check it")
        elif lvl == "chromosome" and asm == "0":
            level_warn.append(f"'{name}': column 3 says scaffolds (0) but the headers of "
                              f"fasta/{sp}.fa look like chromosomes - check it")
    if level_warn:
        rep.add("WARN", label, level_warn)
    if errs.count:
        rep.add("ERROR", label, errs.lines("problems"))
        return names
    fixes = []
    if refs and data[0][1] != "0":
        data.remove(refs[0])
        data.insert(0, refs[0])
        fixes.append(f"moved the reference '{refs[0][0]}' to the first line")
    if header:
        fixes.append("removed the header row")
    if cut:
        fixes.append(f"kept the first 3 columns ({cut} rows had more)")
    new = "".join(f"{a} {b} {c}\n" for a, b, c in data)
    old = open(f, "rb").read().decode("latin-1")
    if new != old:
        if not fixes:
            fixes.append("normalised spacing / line endings")
        tmp = w.tmp_for(f)
        with open(tmp, "w", newline="\n") as fh:
            fh.write(new)
        w.commit(f, tmp)
        rep.add("WOULD FIX" if w.check else "FIXED", label, fixes)
    else:
        rep.add("OK", label, [f"{len(data)} species, reference '{data[0][0]}'"])
    return [d[0] for d in data]          # reference first


def prepare_tree(p, w, rep, species_names):
    f = p.path("Ancestor_seq_reconstruction", "tree.txt")
    if not os.path.isfile(f):
        return
    label = p.rel(f)
    raw = open(f, "rb").read().decode("latin-1")
    text = re.sub(r"\s+", "", raw.lstrip("﻿\xef\xbb\xbf"))
    fixes = []
    if text and not text.endswith(";"):
        text += ";"
        fixes.append("added the missing ';' at the end")
    errs = []
    try:
        tree = parse_newick(text)
    except (ValueError, IndexError) as e:
        rep.add("ERROR", label, [f"not valid Newick: {e}"])
        return
    leaves = [n["name"] for n, _ in walk(tree) if not n["children"]]
    for n, root in walk(tree):
        if n["children"] and len(n["children"]) != 2:
            errs.append(f"node with {len(n['children'])} children - the tree must be strictly "
                        f"bifurcating ({len(n['children'])} -> 2)")
        if not root and n["length"] in (None, ""):
            what = n["name"] or "an internal node"
            errs.append(f"missing branch length for {what}")
        elif n["length"]:
            try:
                float(n["length"])
            except ValueError:
                errs.append(f"branch length '{n['length']}' is not a number")
    if any(not x for x in leaves):
        errs.append("a leaf has no name")
    ats = text.count("@")
    if ats != 1:
        errs.append(f"mark exactly one node with '@' (the ancestor to reconstruct), found {ats}")
    if species_names is not None:
        missing = sorted(set(species_names) - set(leaves))
        extra = sorted(set(leaves) - set(species_names) - {""})
        if missing:
            errs.append(f"in species_info.txt but not in the tree: {', '.join(missing)}")
        if extra:
            errs.append(f"in the tree but not in species_info.txt: {', '.join(extra)}")
    if errs:
        rep.add("ERROR", label, errs[:MAX_EXAMPLES * 2])
        return
    if text + "\n" != raw:
        if len(fixes) == 0:
            fixes.append("removed whitespace / line breaks")
        tmp = w.tmp_for(f)
        with open(tmp, "w", newline="\n") as fh:
            fh.write(text + "\n")
        w.commit(f, tmp)
        rep.add("WOULD FIX" if w.check else "FIXED", label, fixes)
    else:
        rep.add("OK", label, [f"{len(leaves)} leaves, bifurcating, ancestor marked"])


def prepare_axt(p, w, maps, rep, species_names):
    d = p.path("Ancestor_seq_reconstruction", "LastZ_alignments")
    if not os.path.isdir(d):
        return
    files = sorted(glob.glob(os.path.join(d, "*.axt")))
    if not files:
        if p.stage("run_lastz_alignment"):
            rep.add("SKIP", p.rel(d), ["none needed - run_lastz_alignment computes them"])
        else:
            rep.add("WARN", p.rel(d), ["no .axt files"])
        return
    ref = p.reference
    if species_names:
        stems = {os.path.splitext(os.path.basename(f))[0] for f in files}
        missing = [s for s in species_names[1:] if s not in stems]
        if missing:
            rep.add("WARN", p.rel(d), [f"no .axt file for: {', '.join(missing)} "
                                       f"(expected <name>.axt for each non-reference species "
                                       f"in species_info.txt)"])
    for f in files:
        stem = os.path.splitext(os.path.basename(f))[0]
        query = maps.resolve(stem)
        label = p.rel(f)
        if wait_for_fasta(p, rep, maps, label, ref, stem):
            continue
        tmp = w.tmp_for(f)
        errs = Examples()
        drop = Examples()
        changed = file_has_crlf(f)
        records = 0
        comments = 0
        state = 0                    # 0 header, 1 first sequence, 2 second sequence
        with open(tmp, "w", newline="\n") as out:
            block = []
            skip_block = False
            for lineno, line in read_lines(f):
                s = line.strip()
                if s.startswith("#") and state == 0:
                    comments += 1            # e.g. lastz's header and matrix:
                    out.write(line + "\n")   # harmless, kept as they are
                    continue
                if s != line:
                    changed = True
                if not s:
                    if state in (1, 2):
                        errs.add(f"line {lineno}: blank line inside an alignment block")
                    state = 0                # also ends skipping a bad block
                    continue
                if state == 0:
                    h = s.split()
                    if len(h) != 9:
                        errs.add(f"line {lineno}: alignment header needs 9 fields, got {len(h)}")
                        state = 3            # skip to the next blank line
                        continue
                    msg = None
                    if not is_int(h[0]) or not is_int(h[8]):
                        msg = "fields 1 (id) and 9 (score) must be whole numbers"
                    msg = msg or coords(h[2], h[3], lineno, ("start1", "end1"), True) \
                        or coords(h[5], h[6], lineno, ("start2", "end2"), True)
                    if not msg and h[7] not in ("+", "-"):
                        msg = f"field 8 (strand) must be + or -, got '{h[7]}'"
                    st1, n1 = chrom(maps, ref, h[1], "reference chromosome")
                    if query:
                        st2, n2 = chrom(maps, query, h[4], "query chromosome")
                    else:
                        n2 = to_pos_int(h[4])
                        st2 = "ok" if n2 is not None else "error"
                        if n2 is None:
                            n2 = (f"query chromosome '{h[4]}' is not chr<number> and "
                                  f"no FASTA matches '{stem}'")
                    if msg:
                        errs.add(f"line {lineno}: {msg}")
                        state = 3
                        continue
                    if "error" in (st1, st2):
                        errs.add(f"line {lineno}: {n1 if st1 == 'error' else n2}")
                        state = 3
                        continue
                    skip_block = "drop" in (st1, st2)
                    if skip_block:
                        drop.add(f"line {lineno}: {s[:70]}")
                        changed = True
                    new = " ".join([h[0], f"chr{n1}" if not skip_block else h[1], h[2], h[3],
                                    f"chr{n2}" if not skip_block else h[4], h[5], h[6], h[7], h[8]])
                    if new != s:
                        changed = True
                    block = [new]
                    state = 1
                elif state in (1, 2):
                    bad = set(s) - set("ACGTUNRYSWKMBDHVacgtunryswkmbdhv-")
                    if bad:
                        errs.add(f"line {lineno}: invalid characters {''.join(sorted(bad))!r}")
                    block.append(s)
                    if state == 2:
                        if len(block[1]) != len(block[2]):
                            errs.add(f"line {lineno}: the two sequences of a block differ in length")
                        if not skip_block:
                            out.write("\n".join(block) + "\n\n")
                            records += 1
                        state = 0
                    else:
                        state = 2
        problems = errs.lines("problems")
        if records == 0 and not problems:
            problems = ["no usable alignment blocks"] + drop.lines("blocks on chromosomes not in the FASTA")
        if problems:
            w.discard(tmp)
            rep.add("ERROR", label, problems)
            continue
        if not changed:
            w.discard(tmp)
            rep.add("OK", label, [f"{records} alignment blocks"])
            continue
        fixes = ["chromosome names written as chr<number>, spacing normalised"]
        if drop.count:
            fixes += drop.lines("removed blocks on chromosomes not in the FASTA")
        w.commit(f, tmp)
        rep.add("WOULD FIX" if w.check else "FIXED", label, [f"{records} alignment blocks"] + fixes)


# ── main ─────────────────────────────────────────────────────────────────────

def stamp_inputs(p):
    """Size and modification time of every input file (and the config and
    this script), to skip re-checking unchanged inputs at each `sybr run`."""
    rows = []
    for extra in (p.config_path, os.path.abspath(__file__)):
        if os.path.isfile(extra):
            st = os.stat(extra)
            rows.append(f"{extra}\t{st.st_size}\t{st.st_mtime_ns}")
    for root, dirs, files in os.walk(p.inputs, followlinks=True):
        dirs[:] = sorted(d for d in dirs if os.path.join(root, d) != p.work)
        for f in sorted(files):
            fp = os.path.join(root, f)
            try:
                st = os.stat(fp)
            except OSError:
                continue
            rows.append(f"{p.rel(fp)}\t{st.st_size}\t{st.st_mtime_ns}")
    return "\n".join(rows) + "\n"


def run_pass(p, check, backup):
    w = Writer(p, check, backup)
    rep = Report()
    maps = ChromMaps()
    prepare_fasta_dir(p, w, maps, rep)
    prepare_lengths(p, w, maps, rep)
    prepare_satsuma(p, w, maps, rep)
    prepare_scaffolds(p, w, maps, rep)
    prepare_classification(p, w, maps, rep)
    prepare_annotation(p, w, maps, rep)
    prepare_hgt(p, w, maps, rep)
    names = prepare_species_info(p, w, rep, maps)
    prepare_tree(p, w, rep, names)
    prepare_axt(p, w, maps, rep, names)
    w.close()
    return rep


def write_work_file(p, name, text):
    """Writes into <inputs>/prepare_inputs/ (skipped if that isn't writable)."""
    try:
        os.makedirs(p.work, exist_ok=True)
        with open(os.path.join(p.work, name), "w") as fh:
            fh.write(text)
    except OSError as e:
        print(f"{YELLOW}  (could not write {os.path.join(p.work, name)}: {e.strerror}){NC}")


def ask_yes_no(question):
    """True only for an explicit yes typed at a terminal."""
    try:
        ans = input(question)
    except EOFError:
        return False
    return ans.strip().lower() in ("y", "yes")


def main():
    ap = argparse.ArgumentParser(
        description="Check the format of a SYBR project's input files, show the corrections "
                    "that can be made, and apply them after you confirm.",
        epilog="Exit status: 0 inputs ready; 1 problems that can't be corrected automatically; "
               "2 corrections not applied (declined, or no terminal to ask - use --yes). "
               "Originals are kept in <inputs>/prepare_inputs/original/.")
    ap.add_argument("--project", default=".", help="project folder (default: current folder)")
    ap.add_argument("--inputs", help="inputs folder (default: from the config, usually <project>/inputs)")
    ap.add_argument("--config", help="config file (default: <project>/run_sybr_config.yaml)")
    ap.add_argument("--check", action="store_true", help="only report, change nothing, don't ask")
    ap.add_argument("-y", "--yes", action="store_true",
                    help="apply the corrections without asking (batch jobs)")
    ap.add_argument("--no-backup", action="store_true", help="don't keep the original files")
    ap.add_argument("--from-run", action="store_true",
                    help="called by `sybr run`: skip unchanged inputs, word messages for the run")
    a = ap.parse_args()

    p = Project(a.project, a.inputs, a.config)
    if not os.path.isdir(p.inputs):
        print(f"{RED}inputs folder not found: {p.inputs}{NC}", file=sys.stderr)
        return 1
    backup = not a.no_backup
    stamp_file = os.path.join(p.work, "checked_inputs.tsv")
    stop = "The pipeline was stopped; nothing was run." if a.from_run else "No files were changed."
    rerun = "sybr run" if a.from_run else "sybr prepare"

    if a.from_run and os.path.isfile(stamp_file):
        with open(stamp_file) as fh:
            if fh.read() == stamp_inputs(p):
                print(f"{GREEN}✔ Input correction: inputs unchanged since the last check "
                      f"- not checked again.{NC}")
                return 0

    print()
    print(f"{BOLD}SYBR — input check and correction{' (check only)' if a.check else ''}{NC}")
    print(f"inputs    : {p.inputs}")
    print(f"reference : {p.reference or '(reference_name not set in the config)'}")
    print()

    # 1. check only: nothing is changed before the user has seen the plan
    rep = run_pass(p, check=True, backup=backup)
    rep.print()
    print()

    def save_report(r):
        import io
        buf = io.StringIO()
        r.print(out=buf, color=False)
        write_work_file(p, "report.txt", buf.getvalue())

    if rep.errors:
        if not a.check:
            save_report(rep)
        print(f"{RED}✗ {rep.errors} file(s) have problems that can't be corrected automatically "
              f"(see ERROR above).{NC}")
        print(f"  Fix them by hand, then run `{rerun}` again. {stop}")
        if rep.fixed:
            print(f"  ({rep.fixed} other file(s) can be corrected; that will be offered once the "
                  f"errors are fixed.)")
        return 1

    if not rep.fixed:
        print(f"{GREEN}✔ All input files are in the expected format; nothing to correct.{NC}")
        if not a.check:
            write_work_file(p, os.path.basename(stamp_file), stamp_inputs(p))
        return 0

    if a.check:
        print(f"{CYAN}✎ {rep.fixed} file(s) can be corrected (WOULD FIX above).{NC} "
              f"Run `sybr prepare` to review and apply the corrections.")
        return 0

    # 2. confirmation
    print(f"{CYAN}✎ {rep.fixed} file(s) can be corrected as listed under WOULD FIX above.{NC}")
    if backup:
        print(f"  The current versions will be kept in {os.path.join(p.work, 'original')}")
    if a.yes:
        print("  Applying them (--yes).")
    elif not sys.stdin.isatty():
        print(f"{RED}✗ These corrections need your confirmation, but there is no terminal to ask "
              f"(e.g. a batch job).{NC}")
        print(f"  Review and apply them with `sybr prepare`, or rerun with --yes "
              f"(`sybr run --yes ...`) to accept them. {stop}")
        return 2
    elif not ask_yes_no(f"{BOLD}Apply these corrections? [y/N] {NC}"):
        print(f"{YELLOW}Corrections not applied.{NC} {stop}")
        print("  SyBR needs the inputs in this format: correct them yourself, or run again and "
              "answer y.")
        return 2

    # 3. apply, then confirm the result
    applied = run_pass(p, check=False, backup=backup)
    print()
    applied.print()
    save_report(applied)
    print()
    if applied.errors:
        print(f"{RED}✗ {applied.errors} file(s) still have problems after the corrections "
              f"(see ERROR above). {stop.replace('nothing was run', 'nothing else was run')}{NC}")
        return 1
    after = run_pass(p, check=True, backup=backup)
    if after.errors:
        print(f"{RED}✗ The corrected inputs still don't pass the check:{NC}")
        after.print()
        print(f"  {stop}")
        return 1
    write_work_file(p, os.path.basename(stamp_file), stamp_inputs(p))
    print(f"{GREEN}✔ {applied.fixed} file(s) corrected; all input files are now in the expected "
          f"format.{NC}")
    if backup:
        print(f"  previous versions: {os.path.join(p.work, 'original')}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
