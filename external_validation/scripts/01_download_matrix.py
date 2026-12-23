# -*- coding: utf-8 -*-
"""
01 并行分块下载 GEO series matrix（HTTPS, stdlib urllib, Range 续传, 4 工作线程）。
输出: external_validation/data/<GSE>/<GSE>_series_matrix.txt.gz
分块临时文件: <GSE>.part-<i>；全部完成后合并、校验 gzip、清理分块。
健壮性: 分块失败重新入队（最多 6 轮）；合并前逐块校验，缺失/损坏块补下；不抛线程致命错误。
"""
import urllib.request, ssl, gzip, time, threading, queue
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent
DATA = BASE / "data"
ctx = ssl.create_default_context(); ctx.check_hostname = False; ctx.verify_mode = ssl.CERT_NONE

SERIES = {
    "GSE68465": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE68nnn/GSE68465/matrix/GSE68465_series_matrix.txt.gz",
    "GSE72094": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE72nnn/GSE72094/matrix/GSE72094_series_matrix.txt.gz",
}

N_WORKERS = 4
CHUNK = 2 * 1 << 20  # 2 MB
MAX_ROUNDS = 6
lock = threading.Lock()


def head_size(url: str) -> int:
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0", "Range": "bytes=0-0"})
    with urllib.request.urlopen(req, timeout=30, context=ctx) as r:
        cr = r.headers.get("Content-Range")
        if cr and "/" in cr:
            return int(cr.split("/")[1])
        return int(r.headers.get("Content-Length", 0))


def fetch_chunk(url: str, a: int, b: int, part: Path, retries: int = 6) -> int:
    expect = b - a + 1
    if part.exists() and part.stat().st_size == expect:
        return expect
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0", "Range": f"bytes={a}-{b}"})
            with urllib.request.urlopen(req, timeout=60, context=ctx) as r, open(part, "wb") as f:
                while True:
                    c = r.read(1 << 16)
                    if not c:
                        break
                    f.write(c)
            if part.stat().st_size == expect:
                return expect
        except Exception as e:  # noqa: BLE001
            print(f"  [retry {attempt}/{retries}] {part.name}: {type(e).__name__} {e}")
            time.sleep(min(15, 3 * attempt))
    raise RuntimeError(f"分块下载失败: {part.name}")


def download(url: str, gse: str, dst: Path) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    total = head_size(url)
    nchunks = (total + CHUNK - 1) // CHUNK
    print(f"[{gse}] {total/1e6:.2f} MB, {nchunks} 块 x {CHUNK/1e6:.1f} MB, workers={N_WORKERS}")

    chunks = []
    for i in range(nchunks):
        a = i * CHUNK
        b = min(total - 1, a + CHUNK - 1)
        chunks.append((i, a, b, dst.with_suffix(dst.suffix + f".part-{i}")))

    def good(i, a, b, part):
        return part.exists() and part.stat().st_size == (b - a + 1)

    # 多轮拉取，失败块重新入队
    for rnd in range(1, MAX_ROUNDS + 1):
        todo = [c for c in chunks if not good(*c)]
        if not todo:
            break
        print(f"  [round {rnd}] 待下载 {len(todo)} 块")
        q = queue.Queue()
        for c in todo:
            q.put(c)

        def worker():
            while True:
                try:
                    i, a, b, part = q.get_nowait()
                except queue.Empty:
                    return
                try:
                    fetch_chunk(url, a, b, part)
                except Exception as e:  # noqa: BLE001
                    print(f"  [round {rnd}] 块 {i} 失败: {e}")
                q.task_done()

        threads = [threading.Thread(target=worker, daemon=True) for _ in range(N_WORKERS)]
        for t in threads:
            t.start()
        for t in threads:
            t.join()

    missing = [c for c in chunks if not good(*c)]
    if missing:
        raise RuntimeError(f"仍有 {len(missing)} 块未完成: {[c[0] for c in missing]}")

    # 合并
    with open(dst, "wb") as out:
        for i, a, b, part in chunks:
            with open(part, "rb") as f:
                out.write(f.read())
            part.unlink()

    # gzip 完整性校验：流式读到 EOF
    with gzip.open(dst, "rb") as gz:
        while gz.read(1 << 20):
            pass
    print(f"[OK] {dst.name} {dst.stat().st_size/1e6:.2f} MB, gzip 校验通过")


if __name__ == "__main__":
    for gse, url in SERIES.items():
        dst = DATA / gse / f"{gse}_series_matrix.txt.gz"
        download(url, gse, dst)
