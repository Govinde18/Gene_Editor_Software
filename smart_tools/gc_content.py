"""GC content calculation — windowed and global."""

from __future__ import annotations


class GCContent:
    def global_gc(self, seq: str) -> float:
        s = seq.upper()
        if not s:
            return 0.0
        return (s.count("G") + s.count("C")) / len(s) * 100

    def windowed_gc(self, seq: str, window: int = 100, step: int = 10) -> list[tuple[int, float]]:
        """Return [(position, gc_percent), ...] using sliding window."""
        seq = seq.upper()
        results = []
        n = len(seq)
        for start in range(0, n - window + 1, step):
            sub = seq[start: start + window]
            gc = (sub.count("G") + sub.count("C")) / window * 100
            results.append((start + window // 2, gc))
        return results

    def skew(self, seq: str, window: int = 100, step: int = 10) -> list[tuple[int, float]]:
        """GC skew: (G-C)/(G+C) per window."""
        seq = seq.upper()
        results = []
        n = len(seq)
        for start in range(0, n - window + 1, step):
            sub = seq[start: start + window]
            g = sub.count("G")
            c = sub.count("C")
            skew_val = (g - c) / (g + c) if (g + c) > 0 else 0.0
            results.append((start + window // 2, skew_val))
        return results
