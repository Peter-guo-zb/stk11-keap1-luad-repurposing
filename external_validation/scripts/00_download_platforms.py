# -*- coding: utf-8 -*-
"""
00 下载平台注释并生成 probe->gene symbol 映射。
- GPL96 (HG-U133A): annot.gz（FTP）
- GPL15048 (HuRSTA 自定义 Affy): acc.cgi platform SOFT
输出: data/platforms/probe_map_<GPL>.csv (probe_id, gene_symbol)
"""
import urllib.request, ssl, gzip, csv, io
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent
PLAT = BASE / "data" / "platforms"
PLAT.mkdir(parents=True, exist_ok=True)
ctx = ssl.create_default_context(); ctx.check_hostname = False; ctx.verify_mode = ssl.CERT_NONE

URLS = {
    "GPL96": "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL96/annot/GPL96.annot.gz",
    "GPL15048": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL15048&targ=self&form=text&view=full",
}


def fetch(url: str, dst: Path, retries: int = 3) -> bytes:
    if dst.exists() and dst.stat().st_size > 1000:
        return dst.read_bytes()
    for k in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=60, context=ctx) as r:
                data = r.read()
            dst.write_bytes(data)
            return data
        except Exception as e:  # noqa: BLE001
            print(f"  retry {k+1} {url}: {type(e).__name__} {e}")
    raise RuntimeError(f"下载失败 {url}")


def parse_gpl96(raw: bytes) -> list[tuple[str, str]]:
    txt = gzip.decompress(raw).decode("utf-8", "replace")
    lines = txt.splitlines()
    # 跳过 ^ / ! / # 注释行，找表头
    hi = next(i for i, l in enumerate(lines) if not l.startswith(("^", "!", "#")))
    header = [h.strip() for h in lines[hi].split("\t")]
    def col(name):
        for cand in (name, name.lower(), name.title(), name.title()):
            if cand in header:
                return header.index(cand)
        return None
    cid = col("ID")
    cgene = col("Gene symbol")
    rows = []
    for l in lines[hi + 1:]:
        if not l.strip():
            continue
        f = l.split("\t")
        if len(f) <= max(cid, cgene):
            continue
        sym = f[cgene].strip().strip('"')
        if sym and sym != "---":
            # 多基因探针取首个基因
            first = sym.replace("///", ";").split(";")[0].strip()
            rows.append((f[cid].strip().strip('"'), first))
    return rows


def parse_gpl15048(raw: bytes) -> list[tuple[str, str]]:
    lines = raw.decode("utf-8", "replace").splitlines()
    bi = next(i for i, l in enumerate(lines) if l.startswith("!platform_table_begin"))
    header = [h.strip() for h in lines[bi + 1].split("\t")]
    cid = header.index("ID")
    cgene = header.index("GeneSymbol")
    rows = []
    for l in lines[bi + 2:]:
        if l.startswith("!platform_table_end"):
            break
        f = l.split("\t")
        if len(f) <= max(cid, cgene):
            continue
        sym = f[cgene].strip()
        if sym:
            rows.append((f[cid].strip(), sym))
    return rows


def main():
    gpl96 = fetch(URLS["GPL96"], PLAT / "GPL96.annot.gz")
    m96 = parse_gpl96(gpl96)
    with open(PLAT / "probe_map_GPL96.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f); w.writerow(["probe_id", "gene_symbol"]); w.writerows(m96)
    print(f"GPL96 映射 {len(m96)} probes")

    gpl15 = fetch(URLS["GPL15048"], PLAT / "GPL15048.soft.txt")
    m15 = parse_gpl15048(gpl15)
    with open(PLAT / "probe_map_GPL15048.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f); w.writerow(["probe_id", "gene_symbol"]); w.writerows(m15)
    print(f"GPL15048 映射 {len(m15)} probes")


if __name__ == "__main__":
    main()
