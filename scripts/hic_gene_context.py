"""HUVEC Hi-C context for the four HHT genes (hg38).

Data: 3D Genome Browser 2.0, dataset 120 = HUVEC in situ Hi-C (GSE63525, Rao 2014), hg38.
  hic/api/tad.raw  BED  (TAD calls as served by the browser)
  hic/api/loop.raw BEDPE (loops: chr1 s1 e1 chr2 s2 e2 score count)
  hic/api/pc1.raw  bigWig (compartment PC1)
Usage: python hic_gene_context.py <HHT_work dir>
Output: hic/hic_gene_context.json, hic/hic_gene_context.csv
"""
import json, struct, sys, zlib, csv
from pathlib import Path

W = Path(sys.argv[1])
API = W / "hic" / "api"

GENES = {  # hg38,
    "ENG":    ("chr9", 127815016, 127854658, "-"),
    "ACVRL1": ("chr12", 51907504, 51923361, "+"),
    "SMAD4":  ("chr18", 51030213, 51085042, "+"),
    "GDF2":   ("chr10", 47322454, 47327588, "-"),
}
FLANK = 500_000


# ---------- minimal bigWig reader ----------
class BigWig:
    def __init__(self, path):
        self.b = Path(path).read_bytes()
        magic, = struct.unpack_from("<I", self.b, 0)
        assert magic == 0x888FFC26, hex(magic)
        (_, _, self.chrom_tree, self.data_off, self.index_off) = struct.unpack_from("<HHQQQ", self.b, 4)
        self.chroms = self._chrom_tree()

    def _chrom_tree(self):
        b, off = self.b, self.chrom_tree
        _, _, key_size, _, _ = struct.unpack_from("<IIIIQ", b, off)
        out = {}

        def walk(o):
            is_leaf, _, count = struct.unpack_from("<BBH", b, o)
            o += 4
            for _ in range(count):
                key = b[o:o + key_size].rstrip(b"\0").decode()
                o += key_size
                if is_leaf:
                    cid, size = struct.unpack_from("<II", b, o)
                    out[key] = (cid, size)
                    o += 8
                else:
                    child, = struct.unpack_from("<Q", b, o)
                    o += 8
                    walk(child)
        walk(off + 32)
        return out

    def _blocks(self, cid, start, end):
        b = self.b
        res = []

        def overlaps(sc, sb, ec, eb):
            return (sc, sb) < (cid, end) and (ec, eb) > (cid, start)

        def walk(o):
            is_leaf, _, count = struct.unpack_from("<BBH", b, o)
            o += 4
            for _ in range(count):
                sc, sb, ec, eb = struct.unpack_from("<IIII", b, o)
                o += 16
                if is_leaf:
                    doff, dsize = struct.unpack_from("<QQ", b, o)
                    o += 16
                    if overlaps(sc, sb, ec, eb):
                        res.append((doff, dsize))
                else:
                    child, = struct.unpack_from("<Q", b, o)
                    o += 8
                    if overlaps(sc, sb, ec, eb):
                        walk(child)
        walk(self.index_off + 48)
        return res

    def intervals(self, chrom, start, end):
        cid, _ = self.chroms[chrom]
        out = []
        for doff, dsize in self._blocks(cid, start, end):
            raw = self.b[doff:doff + dsize]
            try:
                d = zlib.decompress(raw)
            except zlib.error:
                d = raw
            c, s, e, step, span, typ, _, n = struct.unpack_from("<IIIIIBBH", d, 0)
            o = 24
            for i in range(n):
                if typ == 1:
                    a, z, v = struct.unpack_from("<IIf", d, o); o += 12
                elif typ == 2:
                    a, v = struct.unpack_from("<If", d, o); o += 8; z = a + span
                else:
                    v, = struct.unpack_from("<f", d, o); o += 4; a = s + i * step; z = a + span
                if c == cid and z > start and a < end:
                    out.append((a, z, v))
        return sorted(out)


def read_tads():
    t = []
    for line in (API / "tad.raw").read_text().splitlines():
        f = line.split("\t")
        if len(f) >= 3:
            t.append((f[0], int(f[1]), int(f[2])))
    return t


def read_loops():
    L = []
    for line in (API / "loop.raw").read_text().splitlines():
        f = line.split("\t")
        if len(f) >= 6:
            L.append((f[0], int(f[1]), int(f[2]), f[3], int(f[4]), int(f[5]),
                      float(f[6]) if len(f) > 6 else None, float(f[7]) if len(f) > 7 else None))
    return L


def main():
    tads, loops = read_tads(), read_loops()
    bw = BigWig(API / "pc1.raw")
    rows, full = [], {}
    for g, (ch, s, e, strand) in GENES.items():
        tss = e if strand == "-" else s
        ctad = sorted([t for t in tads if t[0] == ch])
        host = [t for t in ctad if t[1] <= tss < t[2]]
        body_tads = [t for t in ctad if t[1] < e and t[2] > s]
        info = {"gene": g, "chrom": ch, "start": s, "end": e, "strand": strand, "tss": tss}
        if host:
            h = host[0]
            info.update(host_tad=f"{ch}:{h[1]:,}-{h[2]:,}", tad_size_kb=(h[2] - h[1]) / 1e3,
                        dist_tss_to_left_boundary_kb=(tss - h[1]) / 1e3,
                        dist_tss_to_right_boundary_kb=(h[2] - tss) / 1e3,
                        gene_spans_boundary=len(body_tads) > 1)
        else:
            # TSS in a gap between called TADs
            left = max([t for t in ctad if t[2] <= tss], key=lambda t: t[2], default=None)
            right = min([t for t in ctad if t[1] > tss], key=lambda t: t[1], default=None)
            info.update(host_tad="none (TSS in inter-TAD gap)",
                        nearest_left_tad=f"{left[1]:,}-{left[2]:,}" if left else None,
                        nearest_right_tad=f"{right[1]:,}-{right[2]:,}" if right else None,
                        gene_spans_boundary=len(body_tads) > 1)
        win = (ch, s - FLANK, e + FLANK)
        info["tads_in_window"] = [f"{a:,}-{b:,}" for c, a, b in ctad if a < win[2] and b > win[1]]
        pv = bw.intervals(ch, s, e)
        pw = bw.intervals(ch, win[1], win[2])
        if pv:
            vals = [v for _, _, v in pv]
            info["pc1_gene_mean"] = round(sum(vals) / len(vals), 4)
            info["pc1_gene_bins"] = [(a, z, round(v, 4)) for a, z, v in pv]
            info["compartment"] = "A (PC1>0)" if info["pc1_gene_mean"] > 0 else "B (PC1<0)"
        else:
            info["compartment"] = "no PC1 value"
        info["pc1_window_frac_positive"] = round(sum(1 for *_, v in pw if v > 0) / len(pw), 3) if pw else None
        NEAR = 30_000  # anchor overlapping gene body or within 30 kb of it
        anchor = [l for l in loops if l[0] == ch and (
            (l[1] <= e + NEAR and l[2] >= s - NEAR) or (l[4] <= e + NEAR and l[5] >= s - NEAR))]
        info["loops_enclosing_gene"] = [f"{l[1]:,}-{l[2]:,} <-> {l[4]:,}-{l[5]:,}" for l in anchor
                                        if l[2] <= s and l[4] >= e]
        near = [l for l in loops if l[0] == ch and l[1] < win[2] and l[5] > win[1]]
        info["loops_with_anchor_on_gene"] = [f"{l[1]:,}-{l[2]:,} <-> {l[4]:,}-{l[5]:,} (n={l[7]})" for l in anchor]
        info["loops_in_window"] = len(near)
        full[g] = info
        rows.append({k: info.get(k) for k in [
            "gene", "chrom", "start", "end", "strand", "host_tad", "tad_size_kb",
            "dist_tss_to_left_boundary_kb", "dist_tss_to_right_boundary_kb", "gene_spans_boundary",
            "compartment", "pc1_gene_mean", "pc1_window_frac_positive", "loops_in_window"]}
            | {"n_loops_anchor_on_gene": len(anchor)})
    (W / "hic" / "hic_gene_context.json").write_text(json.dumps(full, indent=1, ensure_ascii=False))
    with open(W / "hic" / "hic_gene_context.csv", "w", newline="", encoding="utf-8-sig") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0]))
        wr.writeheader(); wr.writerows(rows)
    print(json.dumps(full, indent=1, ensure_ascii=False))
    print("TADs:", len(tads), "loops:", len(loops), "bigwig chroms:", len(bw.chroms))


if __name__ == "__main__":
    main()
