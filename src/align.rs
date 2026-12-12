//! Places one read on the built-in APOE window: anchor 31-mers give strand and diagonal, a local
//! alignment with affine gaps (bwa-mem scores: match 1, mismatch 4, gap 6 + 1 per base) gives the
//! read base and its quality at rs429358 and rs7412.
//!
//! Both sites are masked in the window during alignment: any base there scores 0. So the
//! alignment never prefers the reference allele (a read ending close to an alternative base is not
//! clipped in front of it), and both alleles are read the same way.
use crate::db::{DEL_ALT, DEL_FLANK, DEL_LEN, DEL_REF, DEL_SPAN, Db, K, OFFSET, RARE, SITES, kmers2};

/// a 31-mer is looked up at every STRIDE-th read position (and at the last one); a read covering a
/// site overlaps the anchor-only exon 4 by far more than STRIDE + 31 bases
pub const STRIDE: usize = 4;
const MATCH: i32 = 1;
const MISMATCH: i32 = -4;
const GAP_OPEN: i32 = -6;
const GAP_EXT: i32 = -1;
/// window bases added on each side of the read's diagonal (largest indel the alignment can place)
const PAD: usize = 40;
/// reads longer than this are not aligned (the full-matrix alignment is for short reads)
pub const MAX_LEN: usize = 1000;

/// minimum alignment score, as bwa-mem's -T
pub fn min_score() -> i32 {
    static V: std::sync::OnceLock<i32> = std::sync::OnceLock::new();
    *V.get_or_init(|| std::env::var("APOE_MIN_SCORE").ok().and_then(|v| v.parse().ok()).unwrap_or(30))
}

/// a site is read only with at least this many aligned bases on each side of it inside the
/// alignment. 1 (before: 5, APOE_FLANK=5) also uses reads that end a few bases after a site; the
/// masked site cannot pull an alignment over it, so the base there is still placed by the bases
/// before it. 222 HPRC genomes thinned to 5x: 183 instead of 176 diplotypes certain, at 10x 219
/// instead of 218, at 15x and 30x all 222 as before; no certain call wrong at any depth (0 and 1
/// gave the same results)
pub fn flank() -> usize {
    static V: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *V.get_or_init(|| std::env::var("APOE_FLANK").ok().and_then(|v| v.parse().ok()).unwrap_or(1))
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Obs {
    /// read base at the site (A, C, G, T, N) or b'-' for a deletion
    pub base: u8,
    pub qual: u8,
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Aln {
    /// 0-based window start and end (exclusive) of the aligned part
    pub start: u32,
    pub end: u32,
    pub reverse: bool,
    pub score: i32,
    /// mismatches and indel bases outside the two sites
    pub edits: u32,
    pub sites: [Option<Obs>; 2],
    /// the base at each rare variant of db::RARE (these positions are not masked: a variant base
    /// is a mismatch like any other), read with the same flank rule; all None with APOE_RARE=0
    pub rare: [Option<Obs>; RARE.len()],
    /// the base at each known variant of db::PANEL, read like the rare variants; empty with
    /// APOE_MIXTURE=0
    pub panel: Vec<Option<Obs>>,
}

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&c| match c {
            b'A' | b'a' => b'T',
            b'C' | b'c' => b'G',
            b'G' | b'g' => b'C',
            b'T' | b't' => b'A',
            _ => b'N',
        })
        .collect()
}

/// anchor hits of a read: (reverse, diagonal) with the most votes; ties go to forward, then to
/// the smaller diagonal, so the choice is the same on every run
pub fn place(db: &Db, s: &[u8]) -> Option<(bool, i64, u32)> {
    if s.len() < K {
        return None;
    }
    let mut votes: Vec<(bool, i64)> = vec![];
    let last = s.len() - K;
    kmers2(s, |i, f, r| {
        if i % STRIDE != 0 && i != last {
            return;
        }
        if let Some(&(p, wfwd)) = db.anchors.get(&f.min(r)) {
            let rfwd = f <= r;
            if rfwd == wfwd {
                votes.push((false, p as i64 - i as i64));
            } else {
                votes.push((true, p as i64 - (s.len() - K - i) as i64));
            }
        }
    });
    if votes.is_empty() {
        return None;
    }
    votes.sort_unstable();
    let (mut best, mut n, mut bn) = (votes[0], 0u32, 0u32);
    for (j, v) in votes.iter().enumerate() {
        n = if j > 0 && votes[j - 1] == *v { n + 1 } else { 1 };
        if n > bn {
            bn = n;
            best = *v;
        }
    }
    Some((best.0, best.1, votes.len() as u32))
}

/// APOE_EXACT=0: every read goes through the full alignment, as before
fn exact_on() -> bool {
    static V: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *V.get_or_init(|| std::env::var("APOE_EXACT").as_deref() != Ok("0"))
}

/// Short cut for a read that equals the window along its diagonal at every base outside the two
/// sites (most reads): the local alignment is then the whole read on that diagonal, with the
/// score of its bases outside the sites, so the matrices are not needed. The result is the same
/// as that of the full alignment; it is not used when the full alignment could differ: a site at
/// the first or last base of the read (a base scoring 0 at the end is left out of a local
/// alignment), or the same read sequence once more within the band (a repeat; the full alignment
/// then takes the first place in its scan order).
fn exact(s: &[u8], q: &[u8], w: &[u8], diag: i64, rev: bool, lo: usize, hi: usize) -> Option<Aln> {
    if diag < 0 {
        return None;
    }
    let d = diag as usize;
    if d + s.len() > w.len() {
        return None;
    }
    let site_pos: Vec<usize> = SITES.iter().map(|x| x.pos - OFFSET).collect();
    let mut score = 0;
    for (i, &b) in s.iter().enumerate() {
        if site_pos.contains(&(d + i)) {
            if i == 0 || i + 1 == s.len() {
                return None;
            }
            continue;
        }
        if b != w[d + i] || b == b'N' {
            return None;
        }
        score += MATCH;
    }
    if score < min_score() {
        return None;
    }
    // the same bases at another start within the band: leave it to the full alignment
    for o in lo..=hi.saturating_sub(s.len()) {
        if o != d && (0..s.len()).all(|i| site_pos.contains(&(o + i)) || s[i] == w[o + i]) {
            return None;
        }
    }
    let fl = flank();
    let mut sites = [None, None];
    for (k, &p) in site_pos.iter().enumerate() {
        if p < d || p >= d + s.len() {
            continue;
        }
        let r = p - d;
        // aligned pairs left and right of the site, as counted on the full alignment
        if r < fl || s.len() - 1 - r < fl {
            continue;
        }
        sites[k] = Some(Obs { base: s[r], qual: if q.len() == s.len() { q[r] } else { NO_QUAL } });
    }
    let mut rare = [None; RARE.len()];
    if crate::db::rare_on() {
        for (k, x) in RARE.iter().enumerate() {
            if k == crate::db::RARE_DEL {
                // no gap on this path: the read shows the whole repeat when it reaches far enough
                let (a, b) = (DEL_SPAN.0 - 1 - OFFSET, DEL_SPAN.1 + 1 - OFFSET);
                if crate::db::del_on() && a >= d + DEL_FLANK && b + DEL_FLANK < d + s.len() {
                    let qual = if q.len() == s.len() { q[a + 1 - d..b - d].iter().copied().min().unwrap() } else { NO_QUAL };
                    rare[k] = Some(Obs { base: DEL_REF, qual });
                }
                continue;
            }
            let p = x.pos - OFFSET;
            if p < d || p >= d + s.len() {
                continue;
            }
            let r = p - d;
            if r < fl || s.len() - 1 - r < fl {
                continue;
            }
            rare[k] = Some(Obs { base: s[r], qual: if q.len() == s.len() { q[r] } else { NO_QUAL } });
        }
    }
    let mut panel = vec![];
    if crate::db::mixture_on() {
        panel = vec![None; crate::db::PANEL.len()];
        for (k, x) in crate::db::PANEL.iter().enumerate() {
            let p = x.0 - OFFSET;
            if p < d || p >= d + s.len() {
                continue;
            }
            let r = p - d;
            if r < fl || s.len() - 1 - r < fl {
                continue;
            }
            panel[k] = Some(Obs { base: s[r], qual: if q.len() == s.len() { q[r] } else { NO_QUAL } });
        }
    }
    Some(Aln { start: d as u32, end: (d + s.len()) as u32, reverse: rev, score, edits: 0, sites, rare, panel })
}

/// align a read (sequencing orientation; qual is Phred without offset, may be empty) to the window
pub fn align(db: &Db, seq: &[u8], qual: &[u8]) -> Option<Aln> {
    align_with(db, seq, qual, exact_on(), fast_on())
}

fn align_with(db: &Db, seq: &[u8], qual: &[u8], short_cut: bool, fast: bool) -> Option<Aln> {
    if seq.len() > MAX_LEN {
        return None;
    }
    let (rev, diag, _) = place(db, seq)?;
    align_at(db, seq, qual, rev, diag, short_cut, fast)
}

/// the alignment of a read that `place` put on `diag` (so a caller that has placed the read
/// does not place it twice)
pub fn align_placed(db: &Db, seq: &[u8], qual: &[u8], rev: bool, diag: i64) -> Option<Aln> {
    if seq.len() > MAX_LEN {
        return None;
    }
    align_at(db, seq, qual, rev, diag, exact_on(), fast_on())
}

fn align_at(db: &Db, seq: &[u8], qual: &[u8], rev: bool, diag: i64, short_cut: bool, fast: bool) -> Option<Aln> {
    let (s, q): (Vec<u8>, Vec<u8>) = if rev {
        (revcomp(seq), qual.iter().rev().copied().collect())
    } else {
        (seq.iter().map(|b| b.to_ascii_uppercase()).collect(), qual.to_vec())
    };
    let w = &db.window;
    let lo = (diag - PAD as i64).max(0) as usize;
    let hi = ((diag + s.len() as i64 + PAD as i64).max(0) as usize).min(w.len());
    if lo >= hi {
        return None;
    }
    let refseg = &w[lo..hi];
    let site_at: Vec<Option<usize>> = SITES.iter().map(|x| (x.pos - OFFSET).checked_sub(lo).filter(|&i| i < refseg.len())).collect();
    let masked = |j: usize| site_at.iter().any(|&x| x == Some(j));
    if short_cut {
        if let Some(a) = exact(&s, &q, w, diag, rev, lo, hi) {
            return Some(a);
        }
    }
    // Gotoh local alignment, read along rows, window segment along columns
    let (n, m) = (s.len(), refseg.len());
    if !fast {
        return align_full(&s, &q, refseg, lo, rev, &site_at);
    }
    // The same matrices as in align_full, filled faster: the three matrices are kept per thread
    // and only their borders are set (every inner cell is written before it is read), and the
    // window bases carry the mask (0 = one of the two sites), so the inner loop has no call.
    // The result is the same cell by cell (APOE_FAST_ALIGN=0: the plain loop, for comparison).
    let col: Vec<u8> = (0..m).map(|j| if masked(j) { 0 } else { refseg[j] }).collect();
    if diag >= lo as i64 {
        if let Some((pairs, best)) = ungapped(&s, refseg, diag as usize - lo, &col) {
            return emit(&s, &q, refseg, lo, rev, &site_at, &pairs, best);
        }
    }
    // The matrices are laid out by anti-diagonal (row k = i + j, slot i): a cell needs only cells
    // of the two anti-diagonals before it, so the cells of one anti-diagonal are independent and
    // the compiler computes several at once. 16-bit values are enough (scores up to MAX_LEN).
    let w1 = n + 1;
    let rows = n + m + 1;
    let mut bufs = BUFS.with(|b| std::mem::take(&mut *b.borrow_mut()));
    let need = rows * w1;
    for v in bufs.iter_mut() {
        if v.len() < need {
            v.resize(need, 0);
        }
    }
    let [mut h, mut e, mut f] = bufs;
    const NEG: i16 = -20000;
    let (go, ge) = ((GAP_OPEN + GAP_EXT) as i16, GAP_EXT as i16);
    // read bases with N as a value that equals no window base; window bases reversed, so that
    // both run forward along an anti-diagonal
    let sq: Vec<u8> = s.iter().map(|&b| if b == b'N' { 1 } else { b }).collect();
    let colr: Vec<u8> = col.iter().rev().copied().collect();
    let mut kmax = vec![0i16; rows];
    let mut scb = vec![0i8; w1];
    for k in 0..rows {
        if k <= m {
            h[k * w1] = 0;
            f[k * w1] = NEG;
        }
        if k >= 1 && k <= n {
            h[k * w1 + k] = 0;
            e[k * w1 + k] = NEG;
        }
        if k < 2 {
            continue;
        }
        let ilo = if k > m { k - m } else { 1 };
        let ihi = n.min(k - 1);
        if ilo > ihi {
            continue;
        }
        let len = ihi - ilo + 1;
        let (h_before, h_rest) = h.split_at_mut(k * w1);
        let h2 = &h_before[(k - 2) * w1 + ilo - 1..][..len];
        let h1l = &h_before[(k - 1) * w1 + ilo - 1..][..len];
        let h1 = &h_before[(k - 1) * w1 + ilo..][..len];
        let hk = &mut h_rest[ilo..][..len];
        let (e_before, e_rest) = e.split_at_mut(k * w1);
        let e1 = &e_before[(k - 1) * w1 + ilo..][..len];
        let ek = &mut e_rest[ilo..][..len];
        let (f_before, f_rest) = f.split_at_mut(k * w1);
        let f1l = &f_before[(k - 1) * w1 + ilo - 1..][..len];
        let fk = &mut f_rest[ilo..][..len];
        let ss = &sq[ilo - 1..][..len];
        let cs = &colr[m + ilo - k..][..len];
        // score of each pair first (bytes), then the three values; plain loops over slices of
        // one length, which the compiler turns into vector code
        let sc = &mut scb[..len];
        for ((o, &a), &c) in sc.iter_mut().zip(ss).zip(cs) {
            // 0 at a masked base, MATCH for the same base, otherwise MISMATCH, without a branch
            *o = (c != 0) as i8 * (MISMATCH as i8 + (a == c) as i8 * (MATCH - MISMATCH) as i8);
        }
        for ((o, &hv), &ev) in ek.iter_mut().zip(h1).zip(e1) {
            *o = (hv + go).max(ev + ge);
        }
        for ((o, &hv), &fv) in fk.iter_mut().zip(h1l).zip(f1l) {
            *o = (hv + go).max(fv + ge);
        }
        for ((((o, &d), &x), &ev), &fv) in hk.iter_mut().zip(h2).zip(sc.iter()).zip(ek.iter()).zip(fk.iter()) {
            *o = (d + x as i16).max(ev).max(fv).max(0);
        }
        let mx = hk.iter().copied().max().unwrap_or(0);
        kmax[k] = mx;
    }
    // the first best cell in the order of the plain loop (read base, then window base)
    let best16 = kmax.iter().copied().max().unwrap_or(0);
    let (mut bi, mut bj) = (0usize, 0usize);
    if best16 > 0 {
        let mut first = (usize::MAX, usize::MAX);
        for k in 2..rows {
            if kmax[k] != best16 {
                continue;
            }
            let ilo = if k > m { k - m } else { 1 };
            for i in ilo..=n.min(k - 1) {
                if h[k * w1 + i] == best16 {
                    first = first.min((i, k - i));
                    break;
                }
            }
        }
        (bi, bj) = first;
    }
    let out = {
        let at = |i: usize, j: usize| (i + j) * w1 + i;
        finish(&s, &q, refseg, lo, rev, &site_at, |i, j| h[at(i, j)] as i32, |i, j| e[at(i, j)] as i32, |i, j| f[at(i, j)] as i32, best16 as i32, bi, bj)
    };
    BUFS.with(|b| *b.borrow_mut() = [h, e, f]);
    out
}

thread_local! {
    /// the three matrices of the alignment, kept between reads of a thread
    static BUFS: std::cell::RefCell<[Vec<i16>; 3]> = const { std::cell::RefCell::new([Vec::new(), Vec::new(), Vec::new()]) };
}

/// APOE_FAST_ALIGN=0: the plain matrix loop and the plain look-up of the positions, as before
fn fast_on() -> bool {
    static V: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *V.get_or_init(|| std::env::var("APOE_FAST_ALIGN").as_deref() != Ok("0"))
}

/// the alignment as it was before the faster loop (same result)
fn align_full(s: &[u8], q: &[u8], refseg: &[u8], lo: usize, rev: bool, site_at: &[Option<usize>]) -> Option<Aln> {
    let masked = |j: usize| site_at.iter().any(|&x| x == Some(j));
    let (n, m) = (s.len(), refseg.len());
    let neg = i32::MIN / 4;
    let mut h = vec![0i32; (n + 1) * (m + 1)];
    let mut e = vec![neg; (n + 1) * (m + 1)]; // gap in the read (deletion), horizontal
    let mut f = vec![neg; (n + 1) * (m + 1)]; // gap in the window (insertion), vertical
    let at = |i: usize, j: usize| i * (m + 1) + j;
    let (mut best, mut bi, mut bj) = (0i32, 0usize, 0usize);
    for i in 1..=n {
        for j in 1..=m {
            let sc = if masked(j - 1) {
                0
            } else if s[i - 1] == refseg[j - 1] && s[i - 1] != b'N' {
                MATCH
            } else {
                MISMATCH
            };
            e[at(i, j)] = (h[at(i, j - 1)] + GAP_OPEN + GAP_EXT).max(e[at(i, j - 1)] + GAP_EXT);
            f[at(i, j)] = (h[at(i - 1, j)] + GAP_OPEN + GAP_EXT).max(f[at(i - 1, j)] + GAP_EXT);
            let v = (h[at(i - 1, j - 1)] + sc).max(e[at(i, j)]).max(f[at(i, j)]).max(0);
            h[at(i, j)] = v;
            if v > best {
                best = v;
                bi = i;
                bj = j;
            }
        }
    }
    finish(s, q, refseg, lo, rev, site_at, |i, j| h[at(i, j)], |i, j| e[at(i, j)], |i, j| f[at(i, j)], best, bi, bj)
}

/// traceback from the best cell and what the aligned read shows at the positions
#[allow(clippy::too_many_arguments)]
fn finish(s: &[u8], q: &[u8], refseg: &[u8], lo: usize, rev: bool, site_at: &[Option<usize>], h: impl Fn(usize, usize) -> i32, e: impl Fn(usize, usize) -> i32, f: impl Fn(usize, usize) -> i32, best: i32, bi: usize, bj: usize) -> Option<Aln> {
    let masked = |j: usize| site_at.iter().any(|&x| x == Some(j));
    if best < min_score() {
        return None;
    }
    // traceback: state 0 = H, 1 = E (deletion), 2 = F (insertion)
    let (mut i, mut j, mut st) = (bi, bj, 0u8);
    let mut pairs: Vec<(Option<usize>, Option<usize>)> = vec![];
    loop {
        match st {
            0 => {
                let v = h(i, j);
                if v == 0 || i == 0 || j == 0 {
                    break;
                }
                let sc = if masked(j - 1) {
                    0
                } else if s[i - 1] == refseg[j - 1] && s[i - 1] != b'N' {
                    MATCH
                } else {
                    MISMATCH
                };
                if v == h(i - 1, j - 1) + sc {
                    pairs.push((Some(i - 1), Some(j - 1)));
                    i -= 1;
                    j -= 1;
                } else if v == e(i, j) {
                    st = 1;
                } else {
                    st = 2;
                }
            }
            1 => {
                pairs.push((None, Some(j - 1)));
                let open = e(i, j) == h(i, j - 1) + GAP_OPEN + GAP_EXT;
                j -= 1;
                if open {
                    st = 0;
                }
            }
            _ => {
                pairs.push((Some(i - 1), None));
                let open = f(i, j) == h(i - 1, j) + GAP_OPEN + GAP_EXT;
                i -= 1;
                if open {
                    st = 0;
                }
            }
        }
    }
    pairs.reverse();
    emit(s, q, refseg, lo, rev, site_at, &pairs, best)
}

/// The alignment of a read that lies on its diagonal without a gap, found without the matrices,
/// when the full alignment must give exactly this: the pairs, or None when that is not certain.
/// `d` is the diagonal inside `refseg` (read base i on window base d + i). Along the diagonal the
/// running score K(i) = max(0, K(i-1) + score) is what the matrix holds there unless another
/// path is better. Every path with a gap scores at most i - 7 at read base i (each base adds at
/// most 1, a gap costs at least 7), so the conditions are:
/// - the best score S on the diagonal is at least n - 6: no path with a gap reaches it;
/// - K(i) >= i - 7 at every base of the aligned part, and the part starts within the first 7
///   bases: the matrix holds K there and 0 before it, so the traceback follows the diagonal
///   and stops where K is 0;
/// - no other diagonal of the matrix can reach S: one that could (at most one mismatch in its
///   middle, the part every stretch of S bases must cover) sends the read to the full alignment.
/// The first best cell in the scan order of the matrix is then the first maximum of K.
fn ungapped(s: &[u8], refseg: &[u8], d: usize, col: &[u8]) -> Option<(Vec<(Option<usize>, Option<usize>)>, i32)> {
    let (n, m) = (s.len(), refseg.len());
    if d + n > m || n < 14 {
        return None;
    }
    let sc = |i: usize, j: usize| -> i32 {
        let c = col[j];
        if c == 0 { 0 } else if s[i] == c && s[i] != b'N' { MATCH } else { MISMATCH }
    };
    let (mut k, mut best, mut b, mut a, mut zero) = (0i32, 0i32, 0usize, 0usize, 0usize);
    let mut ks = Vec::with_capacity(n);
    for i in 0..n {
        k = (k + sc(i, d + i)).max(0);
        ks.push(k);
        if k == 0 {
            zero = i + 1;
        }
        if k > best {
            best = k;
            b = i + 1;
            a = zero;
        }
    }
    if best < n as i32 - 6 || best < min_score() || a > 7 {
        return None;
    }
    // K(i) >= i - 7 with i counted in read bases used (1-based)
    if (a..b).any(|i| ks[i] < i as i32 + 1 - 7) {
        return None;
    }
    // other diagonals: window base j0 + i for read base i, over the part inside the matrix
    let need = best as usize;
    for c in -(n as i64 - 1)..m as i64 {
        if c == d as i64 {
            continue;
        }
        let i0 = (-c).max(0) as usize;
        let i1 = n.min((m as i64 - c) as usize);
        if i1 <= i0 || i1 - i0 < need {
            continue;
        }
        // every stretch of `need` bases covers the middle [i1 - need, i0 + need)
        let (lo, hi) = (i1 - need, i0 + need);
        let mut mis = 0;
        for i in lo..hi {
            let cb = col[(c + i as i64) as usize];
            if cb != 0 && (s[i] != cb || s[i] == b'N') {
                mis += 1;
                if mis == 2 {
                    break;
                }
            }
        }
        if mis < 2 {
            return None;
        }
    }
    Some(((a..b).map(|i| (Some(i), Some(d + i))).collect(), best))
}

/// what an alignment (pairs of read base and window base, in order) shows at the positions
#[allow(clippy::too_many_arguments)]
fn emit(s: &[u8], q: &[u8], refseg: &[u8], lo: usize, rev: bool, site_at: &[Option<usize>], pairs: &[(Option<usize>, Option<usize>)], best: i32) -> Option<Aln> {
    let masked = |j: usize| site_at.iter().any(|&x| x == Some(j));
    let start = pairs.iter().find_map(|p| p.1).unwrap_or(0);
    let end = pairs.iter().rev().find_map(|p| p.1).map_or(0, |x| x + 1);
    let mut edits = 0;
    for &(a, b) in pairs {
        match (a, b) {
            (Some(a), Some(b)) if !masked(b) && s[a] != refseg[b] => edits += 1,
            (None, Some(b)) if !masked(b) => edits += 1,
            (Some(_), None) => edits += 1,
            _ => {}
        }
    }
    let fl = flank();
    // index of the pair at a window position with at least `fl` aligned pairs on each side
    // (the pair itself not counted), from one pass over the pairs
    let mut idx_of = vec![u32::MAX; refseg.len()];
    let mut before = Vec::with_capacity(pairs.len() + 1);
    let mut cnt = 0usize;
    for (i, p) in pairs.iter().enumerate() {
        before.push(cnt);
        if let Some(b) = p.1 {
            idx_of[b] = i as u32;
            if p.0.is_some() {
                cnt += 1;
            }
        }
    }
    before.push(cnt);
    let look = |sa: usize| -> Option<usize> {
        let idx = *idx_of.get(sa)?;
        if idx == u32::MAX {
            return None;
        }
        let idx = idx as usize;
        let (left, right) = (before[idx], cnt - before[idx + 1]);
        (left >= fl && right >= fl).then_some(idx)
    };
    let mut sites = [None, None];
    for (k, sa) in site_at.iter().enumerate() {
        let Some(sa) = *sa else { continue };
        let Some(idx) = look(sa) else { continue };
        sites[k] = Some(match pairs[idx].0 {
            Some(r) => Obs { base: s[r], qual: if q.len() == s.len() { q[r] } else { NO_QUAL } },
            None => Obs { base: b'-', qual: 0 },
        });
    }
    let mut rare = [None; RARE.len()];
    if crate::db::rare_on() {
        for (k, x) in RARE.iter().enumerate() {
            if k == crate::db::RARE_DEL {
                if crate::db::del_on() {
                    rare[k] = del_obs(pairs, s, q, refseg, lo);
                }
                continue;
            }
            let Some(sa) = (x.pos - OFFSET).checked_sub(lo).filter(|&i| i < refseg.len()) else { continue };
            let Some(idx) = look(sa) else { continue };
            rare[k] = Some(match pairs[idx].0 {
                Some(r) => Obs { base: s[r], qual: if q.len() == s.len() { q[r] } else { NO_QUAL } },
                None => Obs { base: b'-', qual: 0 },
            });
        }
    }
    let mut panel = vec![];
    if crate::db::mixture_on() {
        panel = vec![None; crate::db::PANEL.len()];
        for (k, x) in crate::db::PANEL.iter().enumerate() {
            let Some(sa) = (x.0 - OFFSET).checked_sub(lo).filter(|&i| i < refseg.len()) else { continue };
            let Some(idx) = look(sa) else { continue };
            panel[k] = Some(match pairs[idx].0 {
                Some(r) => Obs { base: s[r], qual: if q.len() == s.len() { q[r] } else { NO_QUAL } },
                None => Obs { base: b'-', qual: 0 },
            });
        }
    }
    Some(Aln { start: (lo + start) as u32, end: (lo + end) as u32, reverse: rev, score: best, edits, sites, rare, panel })
}

/// what an aligned read says about the deletion of db::RARE_DEL. The base before and the base
/// after the repeat must be aligned, with DEL_FLANK aligned pairs beyond each. Between them:
/// no gap = the reference (DEL_REF, lowest quality of the repeat bases); exactly DEL_LEN bases
/// of the window missing in one piece, nothing inserted and no mismatch = the deletion (DEL_ALT,
/// lower quality of the two read bases next to the gap, wherever the alignment put the gap in
/// the repeat); anything else says nothing.
fn del_obs(pairs: &[(Option<usize>, Option<usize>)], s: &[u8], q: &[u8], refseg: &[u8], lo: usize) -> Option<Obs> {
    let a = (DEL_SPAN.0 - 1 - OFFSET).checked_sub(lo)?;
    let b = (DEL_SPAN.1 + 1 - OFFSET).checked_sub(lo).filter(|&i| i < refseg.len())?;
    let ia = pairs.iter().position(|p| p.1 == Some(a))?;
    let ib = pairs.iter().position(|p| p.1 == Some(b))?;
    pairs[ia].0?;
    pairs[ib].0?;
    let left = pairs[..ia].iter().filter(|p| p.0.is_some() && p.1.is_some()).count();
    let right = pairs[ib + 1..].iter().filter(|p| p.0.is_some() && p.1.is_some()).count();
    if left < DEL_FLANK || right < DEL_FLANK {
        return None;
    }
    let mid = &pairs[ia + 1..ib];
    if mid.iter().any(|p| p.1.is_none()) {
        return None;
    }
    let ql = |r: usize| if q.len() == s.len() { q[r] } else { NO_QUAL };
    let gaps: Vec<usize> = mid.iter().enumerate().filter(|(_, p)| p.0.is_none()).map(|(i, _)| i).collect();
    if gaps.is_empty() {
        return Some(Obs { base: DEL_REF, qual: mid.iter().filter_map(|p| p.0).map(ql).min().unwrap_or(NO_QUAL) });
    }
    let one_piece = gaps.len() == DEL_LEN && gaps[DEL_LEN - 1] - gaps[0] == DEL_LEN - 1;
    let clean = mid.iter().all(|p| match (p.0, p.1) { (Some(r), Some(j)) => s[r] == refseg[j], _ => true });
    if !one_piece || !clean {
        return None;
    }
    let before = mid[..gaps[0]].iter().rev().find_map(|p| p.0).or(pairs[ia].0)?;
    let after = mid[gaps[DEL_LEN - 1] + 1..].iter().find_map(|p| p.0).or(pairs[ib].0)?;
    Some(Obs { base: DEL_ALT, qual: ql(before).min(ql(after)) })
}

/// quality assumed for a read without base qualities (FASTA-like FASTQ, BAM without QUAL)
pub const NO_QUAL: u8 = 20;

#[cfg(test)]
mod tests {
    use super::*;

    fn read_at(db: &Db, pos: usize, len: usize) -> Vec<u8> {
        let i = pos - OFFSET;
        db.window[i..i + len].to_vec()
    }

    #[test]
    fn reference_read_both_strands() {
        let db = Db::load();
        let r = read_at(&db, 44_908_600, 150);
        let a = align(&db, &r, &[30; 150]).unwrap();
        assert!(!a.reverse);
        assert_eq!(a.start as usize, 44_908_600 - OFFSET);
        assert_eq!(a.sites[0], Some(Obs { base: b'T', qual: 30 }));
        assert_eq!(a.sites[1], None, "rs7412 lies beyond the read end");
        let b = align(&db, &revcomp(&r), &[30; 150]).unwrap();
        assert!(b.reverse);
        assert_eq!(b.sites, a.sites);
        assert_eq!((b.start, b.end, b.edits), (a.start, a.end, 0));
    }

    #[test]
    fn alternative_bases_and_end_of_read() {
        let db = Db::load();
        // e4/e2-like read spanning both sites
        let mut r = read_at(&db, 44_908_670, 170);
        r[44_908_684 - 44_908_670] = b'C';
        r[44_908_822 - 44_908_670] = b'T';
        let a = align(&db, &r, &[]).unwrap();
        assert_eq!(a.sites[0].unwrap().base, b'C');
        assert_eq!(a.sites[1].unwrap(), Obs { base: b'T', qual: NO_QUAL });
        assert_eq!(a.edits, 0);
        // the alternative base 6 bases before the read end is read, not clipped away
        let mut r = read_at(&db, 44_908_684 - 143, 150);
        r[143] = b'C';
        let a = align(&db, &r, &[]).unwrap();
        assert_eq!(a.sites[0].unwrap().base, b'C');
    }

    #[test]
    fn deletion_next_to_site() {
        let db = Db::load();
        let mut r = read_at(&db, 44_908_600, 160);
        r.drain(100..103); // 3 bp deletion 16 bases after rs429358
        let a = align(&db, &r, &[]).unwrap();
        assert_eq!(a.sites[0].unwrap().base, b'T');
        assert_eq!(a.edits, 3);
    }

    #[test]
    fn three_base_deletion_in_the_repeat() {
        let db = Db::load();
        let k = crate::db::RARE_DEL;
        // the reference read shows the whole repeat
        let r = read_at(&db, 44_908_700, 150);
        assert_eq!(align(&db, &r, &[30; 150]).unwrap().rare[k], Some(Obs { base: DEL_REF, qual: 30 }));
        // any three bases in a row of CTCCTCC taken out give the same read: the deletion
        for first in DEL_SPAN.0..=DEL_SPAN.1 + 1 - DEL_LEN {
            let mut d = read_at(&db, 44_908_700, 153);
            d.drain(first - 44_908_700..first - 44_908_700 + DEL_LEN);
            for read in [d.clone(), revcomp(&d)] {
                let a = align(&db, &read, &[30; 150]).unwrap();
                assert_eq!(a.rare[k], Some(Obs { base: DEL_ALT, qual: 30 }), "deletion from {first}");
                assert_eq!(a.sites[1].unwrap().base, b'C', "rs7412 behind the gap is still read");
            }
        }
        // a read that ends less than DEL_FLANK bases behind the repeat says nothing, with or
        // without the deletion
        let end = DEL_SPAN.1 + 1 + DEL_FLANK;
        let r = read_at(&db, end - 150, 150);
        assert_eq!(align(&db, &r, &[30; 150]).unwrap().rare[k], None);
        let r = read_at(&db, end - 149, 150);
        assert_eq!(align(&db, &r, &[30; 150]).unwrap().rare[k].unwrap().base, DEL_REF);
        let mut d = read_at(&db, end - 150, 153);
        d.drain(DEL_SPAN.0 - (end - 150)..DEL_SPAN.0 - (end - 150) + DEL_LEN);
        assert_eq!(align(&db, &d[..148], &[30; 148]).unwrap().rare[k].unwrap().base, DEL_ALT);
        assert_eq!(align(&db, &d[..147], &[30; 147]).unwrap().rare[k], None);
        // two or four bases missing, or a mismatch next to the gap: not this variant
        for n in [2usize, 4] {
            let mut d = read_at(&db, 44_908_700, 150 + n);
            d.drain(DEL_SPAN.0 - 44_908_700..DEL_SPAN.0 - 44_908_700 + n);
            assert_eq!(align(&db, &d, &[30; 150]).unwrap().rare[k], None, "{n} bases missing");
        }
        // APOE_DEL167=0 is checked on whole runs (the switch is read from the environment)
    }

    #[test]
    fn short_cut_equals_full_alignment() {
        // reads without a difference to the window, at every start around the two sites, several
        // lengths, both strands, with reference, alternative and N bases at the sites: the short
        // cut and the full alignment give the same alignment, also where a site is the first or
        // the last base of the read
        let db = Db::load();
        let sites: Vec<usize> = SITES.iter().map(|x| x.pos).collect();
        let (mut n, mut cut) = (0, 0);
        for len in [36usize, 75, 100, 150, 151, 250] {
            for start in (sites[0] - len - 3)..(sites[1] + 4) {
                let base = read_at(&db, start, len);
                for variant in 0..4 {
                    let mut r = base.clone();
                    for (k, &p) in sites.iter().enumerate() {
                        if p >= start && p < start + len {
                            match (variant, k) {
                                (1, 0) | (3, 0) => r[p - start] = SITES[0].alt,
                                (2, 1) | (3, 1) => r[p - start] = SITES[1].alt,
                                _ => {}
                            }
                            if variant == 3 && (start + len) % 5 == 0 {
                                r[p - start] = b'N';
                            }
                        }
                    }
                    let q: Vec<u8> = (0..len).map(|i| 20 + (i % 20) as u8).collect();
                    for rc in [false, true] {
                        let (rr, qq) = if rc { (revcomp(&r), q.iter().rev().copied().collect::<Vec<u8>>()) } else { (r.clone(), q.clone()) };
                        let full = align_with(&db, &rr, &qq, false, false);
                        let fast = align_with(&db, &rr, &qq, true, true);
                        assert_eq!(fast, full, "start {start} len {len} variant {variant} reverse {rc}");
                        n += 1;
                        let w = &db.window;
                        if let Some(a) = &full {
                            let d = a.start as usize;
                            let s = if rc { revcomp(&rr) } else { rr.clone() };
                            cut += exact(&s, &qq, w, d as i64, rc, d.saturating_sub(40), (d + len + 40).min(w.len())).is_some() as u32;
                        }
                    }
                }
            }
        }
        assert!(n > 5000 && cut > n / 2, "{cut} of {n} reads took the short cut");
    }

    #[test]
    fn foreign_read_is_not_placed() {
        let db = Db::load();
        let r: Vec<u8> = (0..150).map(|i| b"ACGT"[(i * 7 + i / 3) % 4]).collect();
        assert!(align(&db, &r, &[]).is_none());
    }
    /// the faster paths (matrix by anti-diagonals, reads without a gap found without the matrix)
    /// give the same alignment as the plain matrix loop: reads from all over the window with
    /// random substitutions, N, an insertion or a deletion and foreign ends
    #[test]
    fn fast_paths_equal_the_plain_alignment() {
        let db = Db::load();
        let w = &db.window;
        let mut x = 0x2545F4914F6CDD1Du64;
        let mut rnd = |n: usize| -> usize {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            (x % n as u64) as usize
        };
        let (mut n, mut found, mut differ_len) = (0, 0, 0);
        for round in 0..6000 {
            let len = [36usize, 75, 100, 125, 150, 151, 250][rnd(7)];
            // every third read near the two sites and the deletion repeat
            let start = if round % 3 == 0 { SITES[0].pos - OFFSET - rnd(len + 150).min(SITES[0].pos - OFFSET) } else { rnd(w.len() - len - 20) };
            let mut r = w[start..start + len].to_vec();
            for _ in 0..[0usize, 1, 1, 2, 3, 6][rnd(6)] {
                let p = rnd(r.len());
                r[p] = b"ACGTN"[rnd(5)];
            }
            match rnd(8) {
                0 => {
                    let p = 1 + rnd(r.len() - 2);
                    for _ in 0..1 + rnd(12) {
                        r.insert(p, b"ACGT"[rnd(4)]);
                    }
                }
                1 => {
                    let p = 1 + rnd(r.len() - 14);
                    r.drain(p..p + 1 + rnd(12));
                }
                2 => {
                    let k = 1 + rnd(30).min(r.len() / 2);
                    for b in r.iter_mut().take(k) {
                        *b = b"ACGT"[rnd(4)];
                    }
                }
                3 => {
                    let k = 1 + rnd(30).min(r.len() / 2);
                    let l = r.len();
                    for b in r.iter_mut().skip(l - k) {
                        *b = b"ACGT"[rnd(4)];
                    }
                }
                _ => {}
            }
            let q: Vec<u8> = (0..r.len()).map(|i| 10 + (i % 30) as u8).collect();
            let (rr, qq) = if rnd(2) == 0 { (revcomp(&r), q.iter().rev().copied().collect::<Vec<u8>>()) } else { (r.clone(), q.clone()) };
            let plain = align_with(&db, &rr, &qq, false, false);
            assert_eq!(align_with(&db, &rr, &qq, false, true), plain, "round {round}: matrix by anti-diagonals");
            assert_eq!(align_with(&db, &rr, &qq, true, true), plain, "round {round}: with both short cuts");
            assert_eq!(align_with(&db, &rr, &qq, true, false), plain, "round {round}: with the first short cut");
            n += 1;
            if let Some(a) = &plain {
                found += 1;
                differ_len += ((a.end - a.start) as usize != rr.len()) as u32;
            }
        }
        assert!(found > n * 3 / 4 && differ_len > 500, "{found} of {n} aligned, {differ_len} with a gap or a cut end");
    }
}
