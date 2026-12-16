"""Resolve overlapping domain hits into a non-overlapping architecture.

This module is a Python port of the hit-resolving algorithm of
cath-resolve-hits, part of cath-tools
(https://github.com/UCLOrengoGroup/cath-tools), written by Tony Lewis and
released under the GNU General Public License, version 3 or later.
See Lewis et al. (2019), "cath-resolve-hits: a new tool that resolves domain
matches suspiciously quickly", Bioinformatics 35(10):1766-1767.

Copyright (C) Tony Lewis (original C++ implementation)

This program is free software: you can redistribute it and/or modify it
under the terms of the GNU General Public License as published by the Free
Software Foundation, either version 3 of the License, or (at your option)
any later version.  This program is distributed in the hope that it will be
useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General
Public License for more details.
"""

import math
import re
from bisect import bisect_right
from dataclasses import dataclass, field
from typing import Iterable


@dataclass(frozen=True, slots=True)
class Settings:
    trim_full_length: int = 30  # --overlap-trim-spec n/m
    trim_total: int = 10
    min_seg_length: int = 7  # --min-seg-length
    min_gap_length: int = 30  # --min-gap-length
    worst_permissible_bitscore: float = 10.0  # --worst-permissible-bitscore
    min_dc_hmm_coverage: float | None = None  # --min-dc-hmm-coverage (fraction))


@dataclass(frozen=True, slots=True)
class AlignedRegion:
    hmm_start: int
    seq_start: int
    length: int

    def __str__(self) -> str:
        return (
            f"{self.hmm_start}-{self.hmm_start + self.length - 1},"
            f"{self.seq_start}-{self.seq_start + self.length - 1}"
        )


Segment = tuple[int, int]


@dataclass(slots=True)
class FullHit:
    """A hit as given in input (segments are untrimmed)."""

    label: str
    segments: list[Segment]
    score: float  # bit score, or a ready-to-use score if crh_score is True
    crh_score: bool = False  # score is used as is (raw input), not a bit score
    data: object = None  # caller's data (e.g. the HMMER domain)
    aligned_regions: list[AlignedRegion] = field(default_factory=list)


@dataclass(slots=True)
class ResolvedHit:
    hit: FullHit
    resolved: list[
        tuple[int, int]
    ]  # residue ranges (inclusive) after resolving overlaps


# --------------------------------------------------------------------------- #
# Segments and trimming
# --------------------------------------------------------------------------- #
def _total_trimming(length: int, s: Settings) -> int:
    if length == 0:
        return 0
    elif length >= s.trim_full_length:
        return s.trim_total

    return ((length - 1) * s.trim_total) // (s.trim_full_length - 1)


def _start_trimming(length: int, s: Settings) -> int:
    return _total_trimming(length, s) // 2


def _stop_trimming(length: int, s: Settings) -> int:
    total = _total_trimming(length, s)
    return total // 2 + total % 2


def _trim(seg: Segment, s: Settings) -> Segment:
    length = seg[1] - seg[0]
    return seg[0] + _start_trimming(length, s), seg[1] - _stop_trimming(length, s)


def _midpoint_less(a: Segment, b: Segment) -> bool:
    return a[0] + a[1] < b[0] + b[1]


def _total_length(segs: list[Segment]) -> int:
    return sum(b - a for a, b in segs)


def _first_is_not_outside_second(a: list[Segment], b: list[Segment]) -> bool:
    if a[0][0] < b[0][0] or a[-1][1] > b[-1][1]:
        return False

    j = 0
    for start, stop in a:
        while j < len(b) and stop > b[j][1]:
            j += 1
        if j == len(b) or start < b[j][0]:
            return False

    return True


def _one_covers_other(a: list[Segment], b: list[Segment]) -> bool:
    la, lb = _total_length(a), _total_length(b)
    if la < lb:
        return _first_is_not_outside_second(a, b)
    elif la > lb:
        return _first_is_not_outside_second(b, a)

    return a == b


def _first_is_shorter_and_within_second(a: list[Segment], b: list[Segment]) -> bool:
    return _total_length(a) < _total_length(b) and _first_is_not_outside_second(a, b)


def _is_better(
    lhs_segs: list[Segment],
    lhs_score: float,
    lhs_key: str,
    rhs_segs: list[Segment],
    rhs_score: float,
    rhs_key: str,
) -> bool | None:
    """first_hit_is_better(): True, False or None (indeterminate)."""
    if not _one_covers_other(lhs_segs, rhs_segs):
        return None
    elif lhs_score > rhs_score:
        return True if _first_is_not_outside_second(lhs_segs, rhs_segs) else None
    elif lhs_score < rhs_score:
        return False if _first_is_not_outside_second(rhs_segs, lhs_segs) else None
    elif _first_is_shorter_and_within_second(lhs_segs, rhs_segs):
        return True
    elif _first_is_shorter_and_within_second(rhs_segs, lhs_segs):
        return False
    elif lhs_key < rhs_key:
        return True
    elif lhs_key > rhs_key:
        return False
    return None


def _prune_duplicates(hits: list[FullHit]) -> list[FullHit]:
    """Keep the best of hits with identical segments (full_hit_prune_builder)."""
    result: list[FullHit] = []
    index = {}
    for hit in hits:
        key = tuple(hit.segments)
        if key not in index:
            index[key] = len(result)
            result.append(hit)
        else:
            other = result[index[key]]
            if (
                _is_better(
                    hit.segments,
                    hit.score,
                    hit.label,
                    other.segments,
                    other.score,
                    other.label,
                )
                is True
            ):
                result[index[key]] = hit

    return result


# --------------------------------------------------------------------------- #
# Hits used (trimmed segments)
# --------------------------------------------------------------------------- #
@dataclass(slots=True)
class _CalcHit:
    segs: list[Segment]  # trimmed segments
    score: float
    idx: int  # index of the full hit

    @property
    def start(self) -> int:
        return self.segs[0][0]

    @property
    def stop(self) -> int:
        return self.segs[-1][1]

    @property
    def discontig(self) -> bool:
        return len(self.segs) > 1


def _any_interaction(a: _CalcHit, b: _CalcHit) -> bool:
    return a.start < b.stop and b.start < a.stop


def _overlapping(a: _CalcHit, b: _CalcHit) -> bool:
    if not _any_interaction(a, b):
        return False
    return any(x[0] < y[1] and y[0] < x[1] for x in a.segs for y in b.segs)


def _right_intersperses(a: _CalcHit, b: _CalcHit) -> bool:
    """second_right_intersperses_first(a, b)"""
    return (
        a.discontig
        and b.discontig
        and a.start < b.start
        and a.stop < b.stop
        and b.start < a.stop
        and not _overlapping(a, b)
    )


def _right_or_inside_intersperses(a: _CalcHit, b: _CalcHit) -> bool:
    """second_right_or_inside_intersperses_first(a, b)"""
    return (
        a.discontig
        and b.discontig
        and a.start < b.start
        and b.start < a.stop
        and not _overlapping(a, b)
    )


def _crh_score(hit: FullHit) -> float:
    if hit.crh_score:
        return hit.score

    # crh_score_of_pseudo_bitscore() with no length/high-score preference
    power_base = math.sqrt(2)
    max_bitscore = 2000.0
    max_score = 100.0
    return max_score * math.pow(hit.score / max_bitscore, math.pow(power_base, 0.0))


def _calc_hits(full_hits: list[FullHit], s: Settings) -> list[_CalcHit]:
    labels = [h.label for h in full_hits]
    hits = []
    for idx, hit in enumerate(full_hits):
        segs = [
            _trim(seg, s) for seg in hit.segments if seg[1] - seg[0] >= s.min_seg_length
        ]
        if segs:
            hits.append(_CalcHit(segs, _crh_score(hit), idx))

    hits.sort(
        key=lambda h: (h.stop, h.start, h.score, len(h.segs), h.segs, labels[h.idx])
    )

    # Remove hits that are redundant with a better one
    def better(a: _CalcHit, b: _CalcHit):
        return _is_better(
            a.segs,
            a.score,
            (labels[a.idx], a.idx),
            b.segs,
            b.score,
            (labels[b.idx], b.idx),
        )

    active = []
    removed = set()
    for i in range(len(hits) - 1, -1, -1):
        this = hits[i]
        kept = []
        this_removed = False
        for a in active:
            other = hits[a]
            if other.start < this.stop:
                result = better(this, other)
                if result is True:
                    removed.add(a)
                else:
                    kept.append(a)
                    if result is False:
                        removed.add(i)
                        this_removed = True
                        # As in cath-resolve-hits, the rest of the active hits are dropped.
                        # Keeping them would change the results of some hits with the same end.
                        break
        active = kept
        if not this_removed:
            active.append(i)

    return [h for i, h in enumerate(hits) if i not in removed]


# --------------------------------------------------------------------------- #
# Dynamic programming
# --------------------------------------------------------------------------- #
@dataclass(slots=True)
class _Arch:
    score: float = 0.0
    hits: tuple[int, ...] = ()

    def plus(self, score: float, idx: int) -> "_Arch":
        return _Arch(self.score + score, self.hits + (idx,))


_EMPTY = _Arch()


class _BestScan:
    """Best architecture up to each arrow (best_scan_arches)."""

    __slots__ = ("points", "archs", "last")

    def __init__(self) -> None:
        self.points = [0]
        self.archs = [_EMPTY]
        self.last = 0

    def up_to(self, arrow: int) -> _Arch:
        if arrow > self.last:
            raise IndexError("arrow beyond what has been seen")

        return self.archs[bisect_right(self.points, arrow) - 1]

    def so_far(self) -> _Arch:
        return self.archs[-1]

    def extend_up_to(self, arrow: int) -> float:
        if arrow < self.last:
            raise IndexError("arrow before the last seen")

        self.last = arrow
        return self.archs[-1].score

    def add_up_to(self, arrow: int, arch: _Arch) -> None:
        if arrow != self.last + 1:
            raise IndexError("arrow should be one further than the last seen")

        self.points.append(arrow)
        self.archs.append(arch)
        self.last = arrow


def _unmasked_regions_before(mask: list[_CalcHit], arrow: int) -> tuple[Segment, ...]:
    segs = sorted((seg for hit in mask for seg in hit.segs), key=lambda x: x[0])
    results = []
    prev_stop = 0
    for start, stop in segs:
        if start >= arrow:
            break
        elif start > prev_stop:
            results.append((prev_stop, start))

        prev_stop = stop

    if arrow > prev_stop:
        results.append((prev_stop, arrow))

    return tuple(results)


class _Resolver:
    def __init__(self, hits: list[_CalcHit]):
        self.hits = hits
        self.stops = [h.stop for h in hits]
        self.cache: dict[tuple[Segment, ...], _Arch] = {}
        self.disconts = sorted((h.start, i) for i, h in enumerate(hits) if h.discontig)
        self.discont_starts = [start for start, _ in self.disconts]

    def resolve(self) -> _Arch:
        max_stop = max(self.stops) - 1 if self.hits else 0
        return self._best_in_region([], 0, max_stop + 1, _EMPTY)

    def _arrows_to_cache(self, mask: list[_CalcHit], start_arrow: int) -> list[int]:
        """Starts of discontiguous hits interspersed with all hits of the mask."""
        if not mask:
            return []

        max_first_seg_stop = max(h.segs[0][1] for h in mask)
        max_last_seg_start = max(h.segs[-1][0] for h in mask)
        lo = bisect_right(self.discont_starts, max_first_seg_stop - 1)  # lower_bound
        hi = bisect_right(self.discont_starts, max_last_seg_start)  # upper_bound
        arrows = set()
        for _, i in self.disconts[lo:hi]:
            x = self.hits[i]
            if (
                all(_right_or_inside_intersperses(y, x) for y in mask)
                and any(_right_intersperses(y, x) for y in mask)
                and x.start >= start_arrow
            ):
                arrows.add(x.start)

        return sorted(arrows)

    def _best_in_region(
        self,
        mask: list[_CalcHit],
        start_arrow: int,
        stop_arrow: int,
        best_upto_start: _Arch,
    ) -> _Arch:
        bests = _BestScan()
        if start_arrow > 0 and best_upto_start.score > 0.0:
            bests.extend_up_to(start_arrow - 1)
            bests.add_up_to(start_arrow, best_upto_start)

        to_cache = self._arrows_to_cache(mask, start_arrow)
        cache_pos = 0

        def cache_up_to(pos_end: int, best: _Arch) -> None:
            nonlocal cache_pos
            for arrow in to_cache[cache_pos:pos_end]:
                self.cache.setdefault(_unmasked_regions_before(mask, arrow), best)
            cache_pos = max(cache_pos, pos_end)

        # Hits that stop in (start_arrow, stop_arrow], grouped by stop
        first = bisect_right(self.stops, start_arrow)
        last = bisect_right(self.stops, stop_arrow)
        i = first
        while i < last:
            current = self.stops[i]
            j = i
            while j < last and self.stops[j] == current:
                j += 1

            # cache the best for arrows before the current position
            k = cache_pos
            while k < len(to_cache) and to_cache[k] < current:
                k += 1

            cache_up_to(k, bests.so_far())

            best_prev = bests.extend_up_to(current - 1)
            best_new = self._best_with_one_of(
                range(i, j), mask, start_arrow, bests, best_prev
            )
            if best_new is not None and best_new.score > best_prev:
                bests.add_up_to(current, best_new)
            else:
                bests.extend_up_to(current)
            i = j

        cache_up_to(len(to_cache), bests.so_far())
        return bests.so_far()

    def _best_with_one_of(
        self,
        indices: Iterable[int],
        mask: list[_CalcHit],
        start_arrow: int,
        bests: _BestScan,
        score_to_beat: float,
    ):
        best = None
        for idx in indices:
            hit = self.hits[idx]
            if any(_overlapping(hit, m) for m in mask):
                continue
            if not hit.discontig:
                complement = bests.up_to(hit.start)
            elif hit.start >= start_arrow:
                complement = self._best_in_region(
                    mask + [hit],
                    hit.segs[0][1],
                    hit.segs[-1][0],
                    bests.up_to(hit.start),
                )
            else:
                new_mask = mask + [hit]
                complement = self._best_in_region(
                    new_mask,
                    start_arrow,
                    hit.segs[-1][0],
                    self.cache[_unmasked_regions_before(new_mask, start_arrow)],
                )
            score = hit.score + complement.score
            if (score > best.score) if best is not None else (score > score_to_beat):
                best = complement.plus(hit.score, idx)

        return best


# --------------------------------------------------------------------------- #
# Final boundaries
# --------------------------------------------------------------------------- #
def _resolved_boundary(a: Segment, b: Segment, s: Settings) -> int | None:
    lhs, rhs = (a, b) if _midpoint_less(a, b) else (b, a)
    if lhs[1] <= rhs[0]:
        return None

    lhs_trim = _stop_trimming(lhs[1] - lhs[0], s)
    rhs_trim = _start_trimming(rhs[1] - rhs[0], s)
    hard_lhs = lhs[1] - lhs_trim
    hard_rhs = rhs[0] + rhs_trim
    if hard_rhs < hard_lhs:
        raise ValueError("cannot resolve boundary for mis-ordered data")

    value = float(lhs_trim) * float(hard_rhs - hard_lhs) / float(lhs_trim + rhs_trim)
    if value > lhs_trim:
        raise ValueError("cannot resolve boundary for non-meeting ends")
    elif value - float(int(value)) != 0.5:
        offset = int(0.5 + value)
    elif lhs_trim > rhs_trim:
        offset = int(value)
    else:
        offset = int(1.0 + value)

    return hard_lhs + offset


def _boundary(
    seg: Segment, others: list[Segment], start: bool, s: Settings
) -> int | None:
    if seg[1] - seg[0] < s.min_seg_length:
        return None
    elif start:
        candidates = [
            x
            for x in others
            if x != seg and _midpoint_less(x, seg) and x[1] - x[0] >= s.min_seg_length
        ]
    else:
        candidates = [
            x
            for x in others
            if x != seg and _midpoint_less(seg, x) and x[1] - x[0] >= s.min_seg_length
        ]

    if not candidates:
        return None

    best = candidates[0]
    for x in candidates[1:]:
        if _midpoint_less(best, x) if start else _midpoint_less(x, best):
            best = x

    return _resolved_boundary(best, seg, s)


def _resolve_boundaries(
    hit: FullHit, selected: list[FullHit], s: Settings
) -> list[tuple[int, int]]:
    others = [seg for other in selected if other is not hit for seg in other.segments]
    resolved = []
    for seg in hit.segments:
        if seg[1] - seg[0] < s.min_seg_length:
            continue
        start = _boundary(seg, others, True, s)
        stop = _boundary(seg, others, False, s)
        start = seg[0] if start is None else start
        stop = seg[1] if stop is None else stop
        resolved.append((start, stop - 1))
    return resolved


# --------------------------------------------------------------------------- #
# Entry points
# --------------------------------------------------------------------------- #
_DC_MODEL = re.compile(r"dc_\w{32}", re.ASCII)


def hit_from_alignment(
    label: str,
    hmm_length: int,
    score: float,
    hmm_from: int,
    hmm_to: int,
    ali_from: int,
    env_from: int,
    env_to: int,
    hmm_alignment: str,
    target_alignment: str,
    settings: Settings = Settings(),
    data: object = None,
) -> FullHit | None:
    """Build a hit from a HMMER domain, or None if it is filtered out.

    Segments come from the alignment: insertions (in the target) of at least
    ``min_gap_length`` residues split the hit, and the first/last segments
    are extended to the envelope.
    """
    if score <= 0:
        return None

    if (
        settings.min_dc_hmm_coverage is not None
        and len(label) == 35
        and _DC_MODEL.fullmatch(label)
        and (hmm_to + 1.0 - hmm_from) / float(hmm_length) < settings.min_dc_hmm_coverage
    ):
        return None
    elif not score >= settings.worst_permissible_bitscore:
        return None

    # Stretches of the alignment: "B" (target only), "A" (model only), "X" (both)
    stretches = []
    for m, t in zip(hmm_alignment, target_alignment, strict=True):
        presence = "B" if m == "." else ("A" if t == "-" else "X")
        if stretches and stretches[-1][0] == presence:
            stretches[-1][1] += 1
        else:
            stretches.append([presence, 1])

    segments = []
    arrow_b = ali_from
    for presence, length in stretches:
        if presence in "XB":
            start = arrow_b
            arrow_b += length
            if presence == "X" or length < settings.min_gap_length:
                if not segments or segments[-1][1] != start:
                    segments.append([start, arrow_b])
                else:
                    segments[-1][1] = arrow_b

    aligned = []
    arrow_a, arrow_b = hmm_from, ali_from
    for presence, length in stretches:
        if presence == "X":
            aligned.append(AlignedRegion(arrow_a, arrow_b, length))
        if presence in "XA":
            arrow_a += length
        if presence in "XB":
            arrow_b += length

    segments[0][0] = env_from
    segments[-1][1] = env_to + 1
    return FullHit(
        label, [tuple(s) for s in segments], score, data=data, aligned_regions=aligned
    )


def resolve(hits: list[FullHit], settings: Settings = Settings()) -> list[ResolvedHit]:
    """Resolve the hits of one query sequence (given in input order).

    Returns the selected hits, ordered by start, with their resolved boundaries.
    """
    full_hits = _prune_duplicates(hits)
    calc_hits = _calc_hits(full_hits, settings)
    arch = _Resolver(calc_hits).resolve()
    selected = sorted((calc_hits[i] for i in arch.hits), key=lambda h: h.start)
    selected_full = [full_hits[h.idx] for h in selected]
    return [
        ResolvedHit(h, _resolve_boundaries(h, selected_full, settings))
        for h in selected_full
    ]
