// perft_cpbug.cpp - perft.cpp with Chesspresso's castling bug added, to show that this one
// bug accounts exactly for the old OEIS values of A285877.
//
// This file is ../perft.cpp plus this header and two #ifdef CHESSPRESSO_BUG blocks (diff
// the two files to see them). Built without -DCHESSPRESSO_BUG it is perft.cpp. Built with
// it:
//   clang++ -O3 -std=c++20 -mcpu=native -DCHESSPRESSO_BUG -o perft_cpbug perft_cpbug.cpp
//   ./perft_cpbug --variant nopawns --depth 5 --to 7
// it gives the values OEIS had before Oct 06 2026: a(5) = 191462298 (also the correct
// value), a(6) = 8509434855 and a(7) = 390020597683. Use that build only for this
// comparison; its self-test is not expected to pass.
//
// The two blocks imitate Chesspresso 0.9.2 (chesspresso/position/Position.java):
//   1. castling-rights update (lines 828-838): an else-if chain, so a move touching two
//      corners clears only the first right it tests;
//   2. castling generation (lines 1643-1656): no check that the rook is on its corner.
// The third ingredient needs no change: like Chesspresso (lines 721-725), makeMove() moves
// the castling rook by XORing its two squares, so castling with no rook on the corner
// creates rooks on both squares.
//
// perft.cpp - multithreaded perft with a lockless, 128-bit-keyed transposition table.
//
// Written to extend OEIS A285874 (chess games after n plies, both sides starting
// without rooks) and its siblings A285873, A285875-A285878, validated against A048987.
// perft(n) is the number of legal move sequences of exactly n plies (a ply is one move by
// one side) from a start position. Games that end by checkmate or stalemate before ply n
// have no continuation and are not counted, matching the OEIS definition.
//
// Method: enumerate the unique positions at a split ply k (with path multiplicities),
// then compute perft(n-k) of each on worker threads sharing one hash table, and sum
// multiplicity * count in 128-bit arithmetic. Leaves are bulk-counted (depth-1 nodes
// count legal moves without making them). Table entries are located by one Zobrist
// key and verified by a second, independent 64-bit key plus depth, so a false hit
// needs a 64-bit collision within a bucket.
//
// Sections of this file:
//   attack tables        knight, king and pawn attacks; magic bitboards for sliders;
//                        Between and Line masks; castling-rights masks
//   position             Zobrist keys, the Pos struct, FEN parsing
//   moves                legal move generation and counting, making a move
//   transposition table  the shared lockless hash table
//   perft                the fast recursive counter and a slow, self-checking reference
//   split-ply frontier   unique positions at the split ply, with multiplicities
//   parallel driver      worker threads, checkpoints, distributed runs, merging
//   self-test            reference counts from OEIS and the Chess Programming Wiki
//   main                 command line
//
// Conventions: squares are numbered 0..63 rank by rank: a1 = 0, b1 = 1, ..., h1 = 7,
// a2 = 8, ..., h8 = 63. A bitboard (U64) is a set of squares, bit s standing for square s.
// Colors are WHITE = 0 and BLACK = 1; piece types are PAWN..KING = 0..5. Castling rights
// are a 4-bit mask: 1 = White kingside (K), 2 = White queenside (Q), 4 = Black kingside
// (k), 8 = Black queenside (q).
//
// Rules scope: as in standard perft (A048987), the halfmove clock, the fullmove number and
// repetitions are ignored. None of the draw rules can end a game early enough to change
// any term computed here.
//
// Build: clang++ -O3 -std=c++20 -mcpu=native -o perft perft.cpp
//        (build.sh picks the compiler and CPU flags and stamps the build ID)

#include <pthread.h>
#include <sys/mman.h>
#include <unistd.h>

#include <algorithm>
#include <atomic>
#include <cerrno>
#include <chrono>
#include <cinttypes>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

using U64 = uint64_t;
using U128 = unsigned __int128;  // GCC/Clang extension; totals can exceed 2^64

#ifndef BUILD_ID
#define BUILD_ID "unversioned"  // build.sh sets source hash, compiler and architecture
#endif

// Bit helpers.
//   lsb(b):    index of the lowest set bit of b. b must be nonzero (undefined for 0).
//   popcnt(b): number of set bits in b.
//   bit(s):    the bitboard holding only square s (0..63).
//   popLsb(b): returns lsb(b) and clears that bit in b. b must be nonzero.
static inline int lsb(U64 b) { return __builtin_ctzll(b); }
static inline int popcnt(U64 b) { return __builtin_popcountll(b); }
static inline U64 bit(int s) { return 1ULL << s; }
static inline int popLsb(U64& b) {
  int s = lsb(b);
  b &= b - 1;
  return s;
}

enum { WHITE, BLACK };                                       // colors; the opponent is c ^ 1
enum { PAWN, KNIGHT, BISHOP, ROOK, QUEEN, KING, NO_PIECE };  // piece types
enum { A1 = 0, B1, C1, D1, E1, F1, G1, H1, A8 = 56, B8, C8, D8, E8, F8, G8, H8 };  // named squares
constexpr int NO_SQ = 64;  // "no square", used for Pos::ep when there is no en passant square

// Files and ranks as bitboards. RANK_3 (RANK_6 for Black) holds the pawns that have just
// made a single push from the start rank and so may push a second time.
constexpr U64 FILE_A = 0x0101010101010101ULL, FILE_H = FILE_A << 7;
constexpr U64 RANK_1 = 0xFFULL, RANK_3 = RANK_1 << 16, RANK_6 = RANK_1 << 40, RANK_8 = RANK_1 << 56;

// ---------------------------------------------------------------- attack tables

// Precomputed attack sets, filled once by initTables():
//   KnightAtt[s], KingAtt[s]: squares attacked by a knight or a king on s.
//   PawnAtt[c][s]: squares attacked by a pawn of color c on s. Equivalently, the squares
//     from which an enemy pawn attacks a piece of color c standing on s, which is how the
//     move generator finds pawn checks.
//   Between[a][b]: squares strictly between a and b if they share a rank, file or
//     diagonal, else 0.
//   Line[a][b]: the whole line through a and b, both included, if they share a rank, file
//     or diagonal, else 0. A pinned piece may move only along Line[king][piece].
static U64 KnightAtt[64], KingAtt[64], PawnAtt[2][64], Between[64][64], Line[64][64];

// Magic-bitboard lookup for one slider type on one square. A slider's attacks depend only
// on which squares of `mask` are occupied: the rays from the square without their last
// square, since a blocker on the board edge changes nothing. index() hashes that
// occupancy to a slot of att[] by multiplying with `magic` and keeping the top bits.
// initMagics() picks magics for which no two occupancies with different attack sets share
// a slot, so the lookup is exact.
//   mask:  the relevant occupancy squares
//   magic: the multiplier
//   att:   this square's slice of RookTable or BishopTable
//   shift: 64 - popcount(mask), so an index has popcount(mask) bits
struct Magic {
  U64 mask, magic;
  U64* att;
  unsigned shift;
  unsigned index(U64 occ) const { return unsigned(((occ & mask) * magic) >> shift); }
};
static Magic RookM[64], BishopM[64];
// Each table holds 2^popcount(mask) slots per square: 102,400 in all for rooks, 5,248 for
// bishops.
static U64 RookTable[0x19000], BishopTable[0x1480];

// Attacks of a rook or bishop on square s, given the occupancy occ of both colors. The
// first piece met in each direction is included whatever its color, so callers remove
// their own pieces. Requires initTables(). A queen's attacks are the union of both.
static inline U64 rookAtt(int s, U64 occ) { return RookM[s].att[RookM[s].index(occ)]; }
static inline U64 bishopAtt(int s, U64 occ) { return BishopM[s].att[BishopM[s].index(occ)]; }

// Ray directions as (rank step, file step).
static const int RookDir[4][2] = {{1, 0}, {-1, 0}, {0, 1}, {0, -1}};
static const int BishopDir[4][2] = {{1, 1}, {1, -1}, {-1, 1}, {-1, -1}};

// slowSlide(s, occ, dir)
//   Purpose: reference slider attacks, found by walking each ray one square at a time.
//            Used only at startup (initMagics, initTables), never during a count.
//   Inputs:  s, a square 0..63; occ, the blocking pieces; dir, four ray directions.
//   Returns: the squares reachable along the rays. Each ray stops at, and includes, the
//            first blocker.
//   Failure modes: none.
static U64 slowSlide(int s, U64 occ, const int dir[4][2]) {
  U64 a = 0;
  for (int d = 0; d < 4; d++) {
    int r = s / 8 + dir[d][0], f = s % 8 + dir[d][1];
    while (r >= 0 && r < 8 && f >= 0 && f < 8) {
      a |= bit(r * 8 + f);
      if (occ & bit(r * 8 + f)) break;
      r += dir[d][0];
      f += dir[d][1];
    }
  }
  return a;
}

// Rng: the xorshift64* pseudo-random generator. Its output is fully determined by the
// seed. A zero seed is replaced by a constant because zero is a fixed point of xorshift.
// The quality is ample for Zobrist keys and the magic search; it is not cryptographic.
//   next(): returns the next 64-bit value.
struct Rng {  // xorshift64*
  U64 s;
  explicit Rng(U64 seed) : s(seed ? seed : 0x9E3779B97F4A7C15ULL) {}
  U64 next() {
    s ^= s >> 12;
    s ^= s << 25;
    s ^= s >> 27;
    return s * 0x2545F4914F6CDD1DULL;
  }
};

// initMagics(M, table, dir)
//   Purpose: finds a magic multiplier for each of the 64 squares of one slider type and
//            fills that slider's attack table.
//   Inputs:  M, the 64 Magic records to fill; table, storage for every square's
//            2^popcount(mask) slots (RookTable or BishopTable); dir, the slider's rays.
//   Output:  M[s] and the table, set up so rookAtt()/bishopAtt() return exact attacks.
//   How:     for each square, list every subset of the mask with its reference attack
//            set. The step b = (b - mask) & mask visits all subsets ("carry-rippler").
//            Then try random sparse candidates until every subset lands in a slot that is
//            unused or already holds the same attack set. A candidate is the AND of three
//            random words. It is skipped if its product with the mask has fewer than 6
//            bits in the top byte. epoch[] marks the slots written by the current
//            candidate, so the table need not be cleared between attempts.
//   Deterministic: the fixed seed gives the same magics on every run and every machine.
//   Failure modes: none in practice; a magic is found within milliseconds. The table
//            sizes are fixed for the standard masks, and a larger mask would overflow them.
static void initMagics(Magic* M, U64* table, const int dir[4][2]) {
  std::vector<U64> occs(4096), refs(4096);
  std::vector<int> epoch(4096, 0);
  int cnt = 0;
  Rng rng(0x5DEECE66DULL);
  U64* t = table;
  for (int s = 0; s < 64; s++) {
    const U64 rankS = RANK_1 << (8 * (s / 8)), fileS = FILE_A << (s % 8);
    const U64 edges = ((RANK_1 | RANK_8) & ~rankS) | ((FILE_A | FILE_H) & ~fileS);
    Magic& m = M[s];
    m.mask = slowSlide(s, 0, dir) & ~edges;
    m.shift = 64 - popcnt(m.mask);
    m.att = t;
    int size = 0;
    U64 b = 0;
    do {
      occs[size] = b;
      refs[size] = slowSlide(s, b, dir);
      size++;
      b = (b - m.mask) & m.mask;
    } while (b);
    t += size;
    for (int i = 0; i < size;) {
      do m.magic = rng.next() & rng.next() & rng.next();
      while (popcnt((m.magic * m.mask) >> 56) < 6);
      ++cnt;
      for (i = 0; i < size; i++) {
        const unsigned idx = m.index(occs[i]);
        if (epoch[idx] < cnt) {
          epoch[idx] = cnt;
          m.att[idx] = refs[i];
        } else if (m.att[idx] != refs[i]) {
          break;
        }
      }
    }
  }
}

// CastleMask[s]: the castling rights that survive a move from or to square s. A move from
// e1 (the king) clears K and Q. Any move from h1, or a capture on h1, clears K; a1 clears
// Q; likewise e8, h8 and a8 for Black. makeMove() ANDs the masks of the from-square and
// the to-square, so 1.Rxh8 (h1 to h8) clears both White's K and Black's k. Chesspresso
// clears only one of them, which is the bug behind the old A285877 a(6) and a(7).
static uint8_t CastleMask[64];

// initTables()
//   Purpose: builds every precomputed table: knight, king and pawn attacks, the magic
//            slider tables, Between, Line and CastleMask.
//   Inputs/outputs: none; fills the global tables above.
//   Must run once before anything else; main() calls it first. It is not thread-safe,
//   which is fine because it runs before any thread starts. Failure modes: none.
static void initTables() {
  for (int s = 0; s < 64; s++) {
    const int r = s / 8, f = s % 8;
    auto add = [&](U64& bb, int dr, int df) {  // add the square (dr, df) away, if on the board
      const int rr = r + dr, ff = f + df;
      if (rr >= 0 && rr < 8 && ff >= 0 && ff < 8) bb |= bit(rr * 8 + ff);
    };
    static const int kn[8][2] = {{1, 2}, {2, 1}, {-1, 2}, {-2, 1}, {1, -2}, {2, -1}, {-1, -2}, {-2, -1}};
    for (auto& d : kn) add(KnightAtt[s], d[0], d[1]);
    for (int dr = -1; dr <= 1; dr++)
      for (int df = -1; df <= 1; df++)
        if (dr || df) add(KingAtt[s], dr, df);
    add(PawnAtt[WHITE][s], 1, -1);
    add(PawnAtt[WHITE][s], 1, 1);
    add(PawnAtt[BLACK][s], -1, -1);
    add(PawnAtt[BLACK][s], -1, 1);
  }
  initMagics(RookM, RookTable, RookDir);
  initMagics(BishopM, BishopTable, BishopDir);
  for (int a = 0; a < 64; a++)
    for (int b = 0; b < 64; b++) {
      if (a == b) continue;
      for (const auto* dir : {RookDir, BishopDir}) {
        if (slowSlide(a, 0, dir) & bit(b)) {
          Line[a][b] = (slowSlide(a, 0, dir) & slowSlide(b, 0, dir)) | bit(a) | bit(b);
          Between[a][b] = slowSlide(a, bit(b), dir) & slowSlide(b, bit(a), dir);
        }
      }
    }
  for (int s = 0; s < 64; s++) CastleMask[s] = 15;
  CastleMask[E1] = 15 & ~3;
  CastleMask[H1] = 15 & ~1;
  CastleMask[A1] = 15 & ~2;
  CastleMask[E8] = 15 & ~12;
  CastleMask[H8] = 15 & ~4;
  CastleMask[A8] = 15 & ~8;
}

// ---------------------------------------------------------------- position

// Two independent Zobrist key sets: key 0 picks the table bucket, key 1 verifies.
// A position's key in set k is the XOR of Z[k][color][piece][square] over its pieces, of
// ZSide[k] if Black is to move, of ZCastle[k][rights], and of ZEp[k][file] if it has an en
// passant square. Key set 0 gives Pos::k1 (table bucket, frontier hash); key set 1 gives
// Pos::k2 (checked against the table entry).
static U64 Z[2][2][6][64], ZSide[2], ZCastle[2][16], ZEp[2][8];

// initZobrist(seed)
//   Purpose: fills both key sets from a pseudo-random stream determined by seed.
//   Inputs:  seed (--seed). Different seeds give unrelated keys, and therefore
//            independent hash collisions and different table layouts. Two runs with
//            different seeds are the basis of the verification.
//   Must run before parseFen() or computeKeys(), because the keys are stored in each Pos.
//   Failure modes: none.
static void initZobrist(U64 seed) {
  Rng r(seed * 0x9E3779B97F4A7C15ULL + 0x632BE59BD9B4E019ULL);
  for (int k = 0; k < 2; k++) {
    for (int c = 0; c < 2; c++)
      for (int p = 0; p < 6; p++)
        for (int s = 0; s < 64; s++) Z[k][c][p][s] = r.next();
    ZSide[k] = r.next();
    for (int i = 0; i < 16; i++) ZCastle[k][i] = r.next();
    for (int i = 0; i < 8; i++) ZEp[k][i] = r.next();
  }
}

// A position.
//   bb[type]:   squares holding that piece type, both colors. The white knights are
//               bb[KNIGHT] & cbb[WHITE].
//   cbb[color]: squares holding that color's pieces.
//   k1, k2:     the two Zobrist keys, kept current by makeMove().
//   stm:        side to move (WHITE or BLACK).
//   ep:         the en passant target square (where a capturing pawn would land), or NO_SQ.
//               It is set only when a pawn of the side to move could capture there, so two
//               positions that differ only in an unusable en passant square compare and
//               hash as equal.
//   castle:     castling rights (1 K, 2 Q, 4 k, 8 q).
// There are no move counters; perft does not need them. sizeof(Pos) is 88 bytes.
struct Pos {
  U64 bb[6];   // by piece type, both colors
  U64 cbb[2];  // by color
  U64 k1, k2;  // Zobrist keys
  uint8_t stm, ep, castle;  // ep is set only when an en passant capture is pseudo-legal
};

// computeKeys(p)
//   Purpose: recomputes p.k1 and p.k2 from scratch: pieces, side to move, castling rights
//            and en passant square.
//   Used by parseFen(), and by perftSlow() to check makeMove()'s incremental updates.
//   Requires initZobrist(). Failure modes: none, given p.ep is NO_SQ or a real square.
static void computeKeys(Pos& p) {
  U64 k[2] = {0, 0};
  for (int i = 0; i < 2; i++) {
    for (int c = 0; c < 2; c++)
      for (int pc = 0; pc < 6; pc++)
        for (U64 b = p.bb[pc] & p.cbb[c]; b;) k[i] ^= Z[i][c][pc][popLsb(b)];
    if (p.stm == BLACK) k[i] ^= ZSide[i];
    k[i] ^= ZCastle[i][p.castle];
    if (p.ep != NO_SQ) k[i] ^= ZEp[i][p.ep & 7];
  }
  p.k1 = k[0];
  p.k2 = k[1];
}

// parseFen(fen, p)
//   Purpose: reads a position in FEN notation.
//   Inputs:  fen. Only the first four fields are used: piece placement, side to move,
//            castling rights and en passant square. The halfmove and fullmove fields are
//            ignored. Missing fields default to White to move, no castling and no en
//            passant square.
//   Output:  p, keys included; returns true on success.
//   Normalizes: castling rights whose king or rook is not on its original square are
//            dropped, and the en passant square is kept only if a pawn of the side to move
//            can capture there.
//   Failure modes: returns false for an unknown piece letter, a piece past the h-file or
//            below rank 1, or a color without exactly one king. Not detected: a rank that
//            describes fewer than 8 squares (the rest are left empty) or has extra empty
//            squares at its end, pawns on the first or last rank, and illegal positions
//            such as the side not to move being in check. Such input gives meaningless
//            counts.
static bool parseFen(const std::string& fen, Pos& p) {
  memset(&p, 0, sizeof p);
  const char* s = fen.c_str();
  int r = 7, f = 0;
  for (; *s && *s != ' '; s++) {
    if (*s == '/') {
      r--;
      f = 0;
    } else if (*s >= '1' && *s <= '8') {
      f += *s - '0';
    } else {
      static const char* pcs = "PNBRQKpnbrqk";
      const char* q = strchr(pcs, *s);
      if (!q || r < 0 || f > 7) return false;
      const int idx = int(q - pcs), sq = r * 8 + f++;
      p.bb[idx % 6] |= bit(sq);
      p.cbb[idx / 6] |= bit(sq);
    }
  }
  while (*s == ' ') s++;
  p.stm = (*s == 'b') ? BLACK : WHITE;
  if (*s) s++;
  while (*s == ' ') s++;
  for (; *s && *s != ' '; s++) {
    if (*s == 'K') p.castle |= 1;
    if (*s == 'Q') p.castle |= 2;
    if (*s == 'k') p.castle |= 4;
    if (*s == 'q') p.castle |= 8;
  }
  // Drop rights whose king or rook is not on its original square.
  const U64 wr = p.bb[ROOK] & p.cbb[WHITE], br = p.bb[ROOK] & p.cbb[BLACK];
  const U64 wk = p.bb[KING] & p.cbb[WHITE], bk = p.bb[KING] & p.cbb[BLACK];
  if (!(wk & bit(E1)) || !(wr & bit(H1))) p.castle &= ~1;
  if (!(wk & bit(E1)) || !(wr & bit(A1))) p.castle &= ~2;
  if (!(bk & bit(E8)) || !(br & bit(H8))) p.castle &= ~4;
  if (!(bk & bit(E8)) || !(br & bit(A8))) p.castle &= ~8;
  while (*s == ' ') s++;
  p.ep = NO_SQ;
  if (*s && *s != '-' && s[1]) {
    const int sq = (s[1] - '1') * 8 + (s[0] - 'a');
    if (sq >= 0 && sq < 64 && (PawnAtt[p.stm ^ 1][sq] & p.bb[PAWN] & p.cbb[p.stm])) p.ep = uint8_t(sq);
  }
  if (popcnt(wk) != 1 || popcnt(bk) != 1) return false;
  computeKeys(p);
  return true;
}

// ---------------------------------------------------------------- moves

// A move packed into 32 bits:
//   bits 0-5   from-square
//   bits 6-11  to-square
//   bits 12-14 moving piece type
//   bits 15-17 promotion piece type, or NO_PIECE
//   bits 18-19 flag: F_NORMAL; F_DOUBLE, a pawn's double push; F_EP, an en passant
//              capture; F_CASTLE, castling, encoded as the king's move (makeMove() moves
//              the rook)
using Move = uint32_t;
enum { F_NORMAL, F_DOUBLE, F_EP, F_CASTLE };

// mkMove(from, to, pc, promo, flag): packs the fields above. No validation.
static inline Move mkMove(int from, int to, int pc, int promo = NO_PIECE, int flag = F_NORMAL) {
  return Move(from | (to << 6) | (pc << 12) | (promo << 15) | (flag << 18));
}

// A list of moves, filled by legalMoves<Us, true>. 256 slots is enough: no chess position
// has more than 218 legal moves.
struct MoveList {
  int n = 0;
  Move m[256];
};

// Pawn shifts from side Us's point of view, applied to every square of a set at once.
// up() moves each square one rank forward. upWest() moves it forward and one file toward
// the a-file, and upEast() forward and toward the h-file. Squares that would wrap around
// the edge of the board are dropped first.
template <int Us>
static inline U64 up(U64 b) { return Us == WHITE ? b << 8 : b >> 8; }
template <int Us>
static inline U64 upWest(U64 b) { return Us == WHITE ? (b & ~FILE_A) << 7 : (b & ~FILE_A) >> 9; }
template <int Us>
static inline U64 upEast(U64 b) { return Us == WHITE ? (b & ~FILE_H) << 9 : (b & ~FILE_H) >> 7; }

// Legal move generation (Gen=true fills ml) or counting (Gen=false returns the count).
//
// legalMoves<Us, Gen>(p, ml)
//   Purpose: generates the legal moves of side Us (Gen = true), or only counts them
//            (Gen = false). Counting builds no list and makes no moves; it is used for
//            bulk counting at the last ply, where most of the time goes.
//   Inputs:  Us, the side to move, which must equal p.stm. p, a legal position with one
//            king per side and the side not to move not in check. ml, an empty MoveList
//            (ml->n == 0) when Gen = true; ignored, pass nullptr, when Gen = false.
//   Returns: the number of legal moves. With Gen = true, ml->m[0..n) holds them.
//   Method:  legal generation with check and pin masks; no move is tried and undone.
//     1. King moves. Each destination is tested with the king removed from the occupancy,
//        so a slider giving check also covers the square behind the king.
//     2. checkers: the enemy pieces giving check. In double check only the king may move.
//     3. target: where other pieces may go. Normally any square not holding one of our
//        pieces. In single check, only the checker's square or a square between it and
//        the king.
//     4. pinned: our pieces that are the only piece between our king and an enemy slider
//        on the same line. They may move only along that line (Line[ksq][s]), so a
//        pinned knight never moves.
//     5. Pawns. Unpinned pawns are handled as whole sets: single and double pushes,
//        captures, and four promotions for each move to the last rank. Pinned pawns are
//        handled one by one, restricted to the pin line, and only when not in check,
//        since a pinned pawn can never resolve a check.
//     6. En passant is checked directly: remove the capturing and the captured pawn, put
//        the capturing pawn on the en passant square, and test whether our king is then
//        attacked. This covers the rare horizontal pin, where both pawns leave the king's
//        rank at once, and captures that do or do not resolve a check.
//     7. Castling needs the right, the king on its home square and not in check, the rook
//        on its corner (checked explicitly, unlike Chesspresso), empty squares in
//        between, and no attack on the squares the king crosses or lands on.
//   Failure modes: none detected at run time. If Us != p.stm, or the position is illegal
//            or inconsistent (no king, overlapping bitboards), the result is meaningless.
//            The generating and counting paths must agree; perftSlow() checks this at
//            every node of the self-test.
template <int Us, bool Gen>
static inline int legalMoves(const Pos& p, MoveList* ml) {
  constexpr int Them = Us ^ 1;
  constexpr int Up = Us == WHITE ? 8 : -8;
  constexpr int West = Us == WHITE ? 7 : -9;
  constexpr int East = Us == WHITE ? 9 : -7;
  constexpr U64 Promo = Us == WHITE ? RANK_8 : RANK_1;
  constexpr U64 Third = Us == WHITE ? RANK_3 : RANK_6;

  const U64 us = p.cbb[Us], them = p.cbb[Them], occ = us | them;
  const int ksq = lsb(p.bb[KING] & us);
  const U64 tP = p.bb[PAWN] & them, tN = p.bb[KNIGHT] & them, tK = p.bb[KING] & them;
  const U64 tBQ = (p.bb[BISHOP] | p.bb[QUEEN]) & them;
  const U64 tRQ = (p.bb[ROOK] | p.bb[QUEEN]) & them;

  int n = 0;
  auto push = [&](Move m) {  // append one move (generation only)
    if constexpr (Gen) ml->m[ml->n++] = m;
  };
  auto emit = [&](int from, U64 to, int pc) {  // moves of one piece to each square of `to`
    if constexpr (Gen) {
      while (to) push(mkMove(from, popLsb(to), pc));
    } else {
      n += popcnt(to);
    }
  };
  auto attacked = [&](int s, U64 o) {  // is square s attacked by Them, with occupancy o?
    return ((PawnAtt[Us][s] & tP) | (KnightAtt[s] & tN) | (KingAtt[s] & tK) | (bishopAtt(s, o) & tBQ) |
            (rookAtt(s, o) & tRQ)) != 0;
  };

  const U64 checkers =
      (PawnAtt[Us][ksq] & tP) | (KnightAtt[ksq] & tN) | (bishopAtt(ksq, occ) & tBQ) | (rookAtt(ksq, occ) & tRQ);

  {  // king moves: test each destination with the king lifted so sliders see through it
    const U64 o = occ ^ bit(ksq);
    U64 cand = KingAtt[ksq] & ~us, ok = 0;
    while (cand) {
      const int s = popLsb(cand);
      if (!attacked(s, o)) ok |= bit(s);
    }
    emit(ksq, ok, KING);
  }
  if (checkers & (checkers - 1)) return Gen ? ml->n : n;  // double check: king moves only

  const U64 target = checkers ? (Between[ksq][lsb(checkers)] | checkers) : ~us;

  // Pins: enemy sliders that would attack the king if only enemy pieces stood on the board
  // ("snipers") pin one of our pieces when exactly one piece lies between, and it is ours.
  U64 pinned = 0;
  for (U64 sn = (rookAtt(ksq, them) & tRQ) | (bishopAtt(ksq, them) & tBQ); sn;) {
    const U64 b = Between[ksq][popLsb(sn)] & occ;
    if (b && !(b & (b - 1))) pinned |= b & us;
  }

  for (U64 b = p.bb[KNIGHT] & us & ~pinned; b;) {
    const int s = popLsb(b);
    emit(s, KnightAtt[s] & target, KNIGHT);
  }
  for (U64 b = (p.bb[BISHOP] | p.bb[QUEEN]) & us; b;) {  // diagonal moves of bishops and queens
    const int s = popLsb(b);
    U64 a = bishopAtt(s, occ) & target;
    if (pinned & bit(s)) a &= Line[ksq][s];
    emit(s, a, (p.bb[QUEEN] & bit(s)) ? QUEEN : BISHOP);
  }
  for (U64 b = (p.bb[ROOK] | p.bb[QUEEN]) & us; b;) {  // straight moves of rooks and queens
    const int s = popLsb(b);
    U64 a = rookAtt(s, occ) & target;
    if (pinned & bit(s)) a &= Line[ksq][s];
    emit(s, a, (p.bb[QUEEN] & bit(s)) ? QUEEN : ROOK);
  }

  const U64 pawns = p.bb[PAWN] & us, empty = ~occ;
  {  // unpinned pawns, set-wise
    const U64 fr = pawns & ~pinned;
    const U64 one = up<Us>(fr) & empty;
    const U64 two = up<Us>(one & Third) & empty & target;
    const U64 s1 = one & target;
    const U64 cw = upWest<Us>(fr) & them & target;
    const U64 ce = upEast<Us>(fr) & them & target;
    if constexpr (Gen) {
      // gen(to, delta, flag): one pawn move to each square of `to`, from delta squares
      // behind it; a move to the last rank becomes four promotions.
      auto gen = [&](U64 to, int delta, int flag) {
        while (to) {
          const int t = popLsb(to), f = t - delta;
          if (bit(t) & Promo) {
            for (int pr = QUEEN; pr >= KNIGHT; pr--) push(mkMove(f, t, PAWN, pr));
          } else {
            push(mkMove(f, t, PAWN, NO_PIECE, flag));
          }
        }
      };
      gen(s1, Up, F_NORMAL);
      gen(two, 2 * Up, F_DOUBLE);
      gen(cw, West, F_NORMAL);
      gen(ce, East, F_NORMAL);
    } else {
      n += popcnt(s1 & ~Promo) + 4 * popcnt(s1 & Promo) + popcnt(two) + popcnt(cw & ~Promo) +
           4 * popcnt(cw & Promo) + popcnt(ce & ~Promo) + 4 * popcnt(ce & Promo);
    }
  }
  if (!checkers) {  // pinned pawns move only along the pin line (and never when in check)
    for (U64 b = pawns & pinned; b;) {
      const int s = popLsb(b);
      const U64 one = up<Us>(bit(s)) & empty;
      const U64 two = up<Us>(one & Third) & empty;
      U64 to = (one | two | (PawnAtt[Us][s] & them)) & Line[ksq][s];
      if constexpr (Gen) {
        while (to) {
          const int t = popLsb(to);
          if (bit(t) & Promo) {
            for (int pr = QUEEN; pr >= KNIGHT; pr--) push(mkMove(s, t, PAWN, pr));
          } else {
            push(mkMove(s, t, PAWN, NO_PIECE, (t - s == 2 * Up) ? F_DOUBLE : F_NORMAL));
          }
        }
      } else {
        n += popcnt(to & ~Promo) + 4 * popcnt(to & Promo);
      }
    }
  }
  if (p.ep != NO_SQ) {  // en passant: verify by testing the king against the resulting occupancy
    const int ep = p.ep, cap = ep - Up;
    for (U64 b = PawnAtt[Them][ep] & pawns; b;) {
      const int s = popLsb(b);
      const U64 o = occ ^ bit(s) ^ bit(ep) ^ bit(cap);
      const bool exposed = ((PawnAtt[Us][ksq] & tP & ~bit(cap)) | (KnightAtt[ksq] & tN) |
                            (bishopAtt(ksq, o) & tBQ) | (rookAtt(ksq, o) & tRQ)) != 0;
      if (!exposed) {
        if constexpr (Gen) push(mkMove(s, ep, PAWN, NO_PIECE, F_EP));
        else n++;
      }
    }
  }
  if (!checkers && p.castle) {
    constexpr int KS = Us == WHITE ? 1 : 4, QS = Us == WHITE ? 2 : 8;
    constexpr int E = Us == WHITE ? E1 : E8;
#ifdef CHESSPRESSO_BUG
    // Chesspresso does not check that the rook is still on its corner: treat every square
    // as holding our rook, so the castling right alone decides.
    const U64 ourR = ~0ULL;
#else
    const U64 ourR = p.bb[ROOK] & us;
#endif
    // Kingside: rook on the h-file corner, f and g empty and not attacked.
    if ((p.castle & KS) && ksq == E && (ourR & bit(E + 3)) && !(occ & (bit(E + 1) | bit(E + 2))) &&
        !attacked(E + 1, occ) && !attacked(E + 2, occ)) {
      if constexpr (Gen) push(mkMove(E, E + 2, KING, NO_PIECE, F_CASTLE));
      else n++;
    }
    // Queenside: rook on the a-file corner, b, c and d empty, c and d not attacked.
    if ((p.castle & QS) && ksq == E && (ourR & bit(E - 4)) && !(occ & (bit(E - 1) | bit(E - 2) | bit(E - 3))) &&
        !attacked(E - 1, occ) && !attacked(E - 2, occ)) {
      if constexpr (Gen) push(mkMove(E, E - 2, KING, NO_PIECE, F_CASTLE));
      else n++;
    }
  }
  return Gen ? ml->n : n;
}

// makeMove<Us>(p, n, m)
//   Purpose: plays move m and writes the resulting position to n. This is copy-make: p is
//            left unchanged, so no unmake is needed. Both Zobrist keys are updated
//            incrementally.
//   Inputs:  p, the position before the move, with side Us to move; m, a legal move of p
//            as produced by legalMoves<Us, true>(p).
//   Output:  n, the position after the move. It must be a different object from p.
//   Handles: captures (the captured piece type is found by scanning bb[]); promotions;
//            en passant (the captured pawn stands behind the target square); castling
//            (the h-file rook goes to the f-file, the a-file rook to the d-file); castling
//            rights (the AND of CastleMask for both squares, so a capture on a corner also
//            removes the victim's right); and the en passant square, which is set after a
//            double push only if an enemy pawn could capture.
//   Failure modes: not checked. A move that is not legal in p gives an inconsistent
//            position. A capture on a square that has a color bit but no piece type would
//            scan past the piece types.
template <int Us>
static inline void makeMove(const Pos& p, Pos& n, Move m) {
  constexpr int Them = Us ^ 1;
  constexpr int Up = Us == WHITE ? 8 : -8;
  const int from = m & 63, to = (m >> 6) & 63, pc = (m >> 12) & 7, promo = (m >> 15) & 7, flag = (m >> 18) & 3;
  const U64 fb = bit(from), tb = bit(to);
  n = p;
  U64 k1 = p.k1, k2 = p.k2;
  if (p.cbb[Them] & tb) {  // capture: remove the captured piece
    int cap = PAWN;
    while (!(p.bb[cap] & tb)) cap++;
    n.bb[cap] ^= tb;
    n.cbb[Them] ^= tb;
    k1 ^= Z[0][Them][cap][to];
    k2 ^= Z[1][Them][cap][to];
  }
  const int placed = promo != NO_PIECE ? promo : pc;  // the piece that lands on `to`
  n.bb[pc] ^= fb;
  n.bb[placed] ^= tb;
  n.cbb[Us] ^= fb | tb;
  k1 ^= Z[0][Us][pc][from] ^ Z[0][Us][placed][to];
  k2 ^= Z[1][Us][pc][from] ^ Z[1][Us][placed][to];
  if (flag == F_EP) {
    const int c = to - Up;
    n.bb[PAWN] ^= bit(c);
    n.cbb[Them] ^= bit(c);
    k1 ^= Z[0][Them][PAWN][c];
    k2 ^= Z[1][Them][PAWN][c];
  } else if (flag == F_CASTLE) {
    const int rf = to > from ? to + 1 : to - 2, rt = to > from ? to - 1 : to + 1;  // rook from, to
    n.bb[ROOK] ^= bit(rf) | bit(rt);
    n.cbb[Us] ^= bit(rf) | bit(rt);
    k1 ^= Z[0][Us][ROOK][rf] ^ Z[0][Us][ROOK][rt];
    k2 ^= Z[1][Us][ROOK][rf] ^ Z[1][Us][ROOK][rt];
  }
#ifdef CHESSPRESSO_BUG
  // Chesspresso's update is an else-if chain, so only the first matching corner is
  // handled. For 1.Rxh8 the h1 test fires (White loses K) and the h8 test is never
  // reached, so Black keeps k although its h8 rook was captured.
  int nc = p.castle;
  if (from == A1 || to == A1) nc &= ~2;
  else if (from == H1 || to == H1) nc &= ~1;
  else if (from == A8 || to == A8) nc &= ~8;
  else if (from == H8 || to == H8) nc &= ~4;
  else if (from == E1) nc &= ~3;
  else if (from == E8) nc &= ~12;
#else
  const int nc = p.castle & CastleMask[from] & CastleMask[to];
#endif
  if (nc != p.castle) {
    n.castle = uint8_t(nc);
    k1 ^= ZCastle[0][p.castle] ^ ZCastle[0][nc];
    k2 ^= ZCastle[1][p.castle] ^ ZCastle[1][nc];
  }
  if (p.ep != NO_SQ) {
    n.ep = NO_SQ;
    k1 ^= ZEp[0][p.ep & 7];
    k2 ^= ZEp[1][p.ep & 7];
  }
  if (flag == F_DOUBLE) {
    const int e = from + Up;
    if (PawnAtt[Us][e] & p.bb[PAWN] & p.cbb[Them]) {
      n.ep = uint8_t(e);
      k1 ^= ZEp[0][e & 7];
      k2 ^= ZEp[1][e & 7];
    }
  }
  n.stm = Them;
  n.k1 = k1 ^ ZSide[0];
  n.k2 = k2 ^ ZSide[1];
}

// moveStr(m)
//   Purpose: the move in long algebraic (UCI) notation: from-square, to-square and a
//            lower-case promotion letter, e.g. "e2e4" or "e7e8q". Castling is written as
//            the king's move, e.g. "e1g1". Used for --divide output and error messages.
//   Failure modes: none.
static std::string moveStr(Move m) {
  std::string s;
  const int from = m & 63, to = (m >> 6) & 63, promo = (m >> 15) & 7;
  s += char('a' + from % 8);
  s += char('1' + from / 8);
  s += char('a' + to % 8);
  s += char('1' + to / 8);
  if (promo != NO_PIECE) s += "pnbrqk"[promo];
  return s;
}

// ---------------------------------------------------------------- transposition table

// TT: maps (position, remaining depth) to perft(depth) of that position. The same position
// is reached by many move orders, and its count is computed once. All worker threads share
// the table without locks.
//
// Entry (16 bytes): data = count << 8 | depth, so count < 2^56 and depth < 256; and
// lock = k2 ^ data. A reader accepts an entry only if lock ^ data == k2 and the depth
// matches. The two words are written separately without synchronization, so a reader can
// see the lock of one write with the data of another; such a torn entry fails the check
// except with probability about 2^-64.
//
// Buckets: W entries filling one cache line, so a probe touches one line. The bucket is
// chosen from k1 with a multiply-high, (k1 * nb) >> 64, which works for any bucket count,
// not just powers of two. A false hit needs a different position in the same bucket with
// the same k2 and depth: about W * 2^-64 per probe, so roughly 10^-6 expected over the
// 10^13 probes of the largest run. A single 64-bit key that also chose the bucket would
// leave only its remaining bits for verification and give hundreds or thousands of false
// hits at that scale.
struct TT {
  struct Entry {
    std::atomic<U64> lock, data;  // lock = k2 ^ data; data = count << 8 | depth
  };
#if defined(__aarch64__)
  static constexpr int W = 8;  // entries per 128-byte bucket (Apple Silicon cache line)
#else
  static constexpr int W = 4;  // entries per 64-byte bucket (x86 cache line)
#endif
  Entry* t = nullptr;
  U64 nb = 0;  // bucket count; any value, since buckets are picked by multiply-high
  size_t bytes = 0;  // size of the mapping

  // init(want)
  //   Purpose: allocates about `want` bytes for the table, rounded down to whole buckets
  //            and at least one bucket, as zero-filled anonymous memory. A zero entry has
  //            depth 0 and never matches a probe (probes use depth >= 2), so no clearing
  //            pass is needed. MAP_NORESERVE lets the mapping exceed the commit limit;
  //            pages are allocated when first touched.
  //   Linux: asks for transparent huge pages and prefaults the table with writes (see
  //            prefault()). Run under `numactl --interleave=all` on multi-socket machines
  //            so the table is spread over all memory controllers.
  //   Failure modes: if mmap fails, prints "mmap: <reason>" and exits with status 1. A
  //            table larger than free RAM is not detected. It pages or is compressed
  //            (about 10x slower), or on Linux the out-of-memory killer may stop the
  //            process during prefault.
  void init(size_t want) {
    nb = std::max<U64>(1, want / (W * sizeof(Entry)));
    bytes = nb * W * sizeof(Entry);
    int flags = MAP_PRIVATE | MAP_ANON;
#ifdef MAP_NORESERVE
    flags |= MAP_NORESERVE;
#endif
    void* mem = mmap(nullptr, bytes, PROT_READ | PROT_WRITE, flags, -1, 0);
    if (mem == MAP_FAILED) {
      perror("mmap");
      exit(1);
    }
#ifdef MADV_HUGEPAGE
    // Linux: transparent huge pages cut TLB misses. The first touch of each 2 MB region must
    // be a write; a read would map the shared huge zero page, which the kernel splits into
    // 4 KB pages on the first write.
    madvise(mem, bytes, MADV_HUGEPAGE);
    prefault(static_cast<char*>(mem), bytes);
#endif
    t = static_cast<Entry*>(mem);
  }

  // prefault(p, n)
  //   Purpose: writes one byte in every 2 MB of [p, p + n), so each region is backed by a
  //            huge page when the table is created, rather than by the shared zero page.
  //            One thread per hardware thread, each taking every T-th region.
  //   Called only on Linux (from init()), before any worker thread starts.
  //   Failure modes: if a thread cannot be created, std::system_error ends the program.
  static void prefault(char* p, size_t n) {
    const size_t step = size_t(2) << 20;
    const size_t T = std::max(1u, std::thread::hardware_concurrency());
    std::vector<std::thread> th;
    for (size_t k = 0; k < T; k++)
      th.emplace_back([=] {
        for (size_t off = k * step; off < n; off += T * step) p[off] = 0;
      });
    for (auto& x : th) x.join();
  }

  // hugePagesMB()
  //   Returns: on Linux, how many MB of this process's memory are backed by transparent
  //            huge pages (AnonHugePages in /proc/self/smaps_rollup). main() prints it so
  //            each log shows whether the table landed on huge pages. Returns -1 where the
  //            file does not exist (macOS, old kernels).
  static long hugePagesMB() {  // Linux only; -1 elsewhere
    FILE* f = fopen("/proc/self/smaps_rollup", "r");
    if (!f) return -1;
    char line[256];
    long kb = -1;
    while (fgets(line, sizeof line, f))
      if (sscanf(line, "AnonHugePages: %ld kB", &kb) == 1) break;
    fclose(f);
    return kb < 0 ? -1 : kb >> 10;
  }
  ~TT() {
    if (t) munmap(t, bytes);
  }

  // bucket(k1): the first entry of k1's bucket. The high 64 bits of the 128-bit product
  // k1 * nb map k1 uniformly onto 0..nb-1.
  Entry* bucket(U64 k1) const { return &t[U64((U128(k1) * nb) >> 64) * W]; }

  // prefetch(k1): asks the CPU to start loading k1's bucket. perft() calls it for all
  // children before recursing into the first, so memory latency overlaps with work.
  void prefetch(U64 k1) const { __builtin_prefetch(bucket(k1)); }

  // probe(k1, k2, depth, out)
  //   Purpose: looks up perft(depth) of the position with keys (k1, k2).
  //   Returns: true on a hit, with the stored count in `out`; false otherwise.
  //   Thread-safe: relaxed atomic loads; the lock check rejects torn entries.
  //   Failure modes: a miss is always safe. A false hit, another position in the bucket
  //            with the same k2 and depth, returns a wrong count; see the estimate above.
  bool probe(U64 k1, U64 k2, int depth, U64& out) const {
    const Entry* b = bucket(k1);
    for (int i = 0; i < W; i++) {
      const U64 d = b[i].data.load(std::memory_order_relaxed);
      const U64 l = b[i].lock.load(std::memory_order_relaxed);
      if ((l ^ d) == k2 && int(d & 0xFF) == depth) {
        out = d >> 8;
        return true;
      }
    }
    return false;
  }

  // store(k1, k2, depth, count)
  //   Purpose: records count = perft(depth) of the position with keys (k1, k2).
  //   Does nothing if the count needs more than 56 bits (only near the root of very deep
  //   runs, where results are few and cheap to recompute) or if the position is already
  //   stored. Otherwise replaces the bucket's entry with the smallest (depth, count),
  //   shallowest first and then smallest subtree, so that expensive deep results survive.
  //   Empty entries have depth 0 and go first.
  //   Thread-safe in the sense that matters: two threads storing into one bucket may
  //   overwrite each other's entries, which only loses cached work, and a reader racing
  //   with the two separate stores sees a torn entry, which the lock check rejects.
  void store(U64 k1, U64 k2, int depth, U64 count) {
    if (count >> 56) return;
    const U64 nd = (count << 8) | U64(depth);
    Entry* b = bucket(k1);
    int victim = 0;
    U64 best = ~0ULL;
    for (int i = 0; i < W; i++) {
      const U64 d = b[i].data.load(std::memory_order_relaxed);
      const U64 l = b[i].lock.load(std::memory_order_relaxed);
      if ((l ^ d) == k2 && int(d & 0xFF) == depth) return;
      const U64 score = ((d & 0xFF) << 56) | (d >> 8);  // replace shallowest, then smallest subtree
      if (score < best) {
        best = score;
        victim = i;
      }
    }
    b[victim].lock.store(k2 ^ nd, std::memory_order_relaxed);
    b[victim].data.store(nd, std::memory_order_relaxed);
  }
};

// ---------------------------------------------------------------- perft

// perft<Us>(p, depth, tt, ttMin)
//   Purpose: counts the move sequences of exactly `depth` plies from p.
//   Inputs:  p, with p.stm == Us; depth >= 1 (perftAny() handles depth 0); tt, the shared
//            table or nullptr; ttMin, the smallest depth that is looked up and stored.
//   Returns: perft(depth) of p. Subtree counts here are far below 2^64; totals are summed
//            in 128 bits by the caller.
//   How:     depth 1 is bulk-counted (legal moves counted, not made). Depth 2 makes each
//            move and bulk-counts the replies. Deeper nodes make all moves first,
//            prefetching each child's table bucket, then recurse. Results with
//            depth >= ttMin are stored in the table.
//   Stack:   one level per ply, each with up to 256 * 88 bytes of children, so the worker
//            threads get 64 MB stacks (runPerft()).
//   Failure modes: a false table hit (see TT) gives a wrong count, which is why every
//            term is computed twice with different keys. Not checked: U64 overflow, which
//            would need a subtree count above 1.8e19.
template <int Us>
static U64 perft(const Pos& p, int depth, TT* tt, int ttMin) {
  constexpr int Them = Us ^ 1;
  if (depth == 1) return U64(legalMoves<Us, false>(p, nullptr));
  const bool useTT = tt && depth >= ttMin;
  U64 r;
  if (useTT && tt->probe(p.k1, p.k2, depth, r)) return r;
  MoveList ml;
  legalMoves<Us, true>(p, &ml);
  r = 0;
  if (depth == 2) {
    Pos c;
    for (int i = 0; i < ml.n; i++) {
      makeMove<Us>(p, c, ml.m[i]);
      r += U64(legalMoves<Them, false>(c, nullptr));
    }
  } else {
    Pos kids[256];
    const bool pf = tt && depth - 1 >= ttMin;
    for (int i = 0; i < ml.n; i++) {
      makeMove<Us>(p, kids[i], ml.m[i]);
      if (pf) tt->prefetch(kids[i].k1);
    }
    for (int i = 0; i < ml.n; i++) r += perft<Them>(kids[i], depth - 1, tt, ttMin);
  }
  if (useTT) tt->store(p.k1, p.k2, depth, r);
  return r;
}

// perftAny(p, depth, tt, ttMin): perft() for whichever side is to move in p; perft(0) = 1.
static U64 perftAny(const Pos& p, int depth, TT* tt, int ttMin) {
  if (depth == 0) return 1;
  return p.stm == WHITE ? perft<WHITE>(p, depth, tt, ttMin) : perft<BLACK>(p, depth, tt, ttMin);
}

// kingAttacked(p, c)
//   Returns: true if the king of color c is attacked in p. perftSlow() uses it to check
//            that no generated move leaves the mover's own king in check.
//   Requires exactly one king of color c. Failure modes: none.
static bool kingAttacked(const Pos& p, int c) {
  const int k = lsb(p.bb[KING] & p.cbb[c]);
  const U64 occ = p.cbb[0] | p.cbb[1], them = p.cbb[c ^ 1];
  return (PawnAtt[c][k] & p.bb[PAWN] & them) || (KnightAtt[k] & p.bb[KNIGHT] & them) ||
         (KingAtt[k] & p.bb[KING] & them) || (bishopAtt(k, occ) & (p.bb[BISHOP] | p.bb[QUEEN]) & them) ||
         (rookAtt(k, occ) & (p.bb[ROOK] | p.bb[QUEEN]) & them);
}

// Reference perft: makes every move, no bulk counting, no table. Cross-checks the
// generator against the counter, incremental keys against recomputed ones, and that
// no generated move leaves the mover's king attacked.
//
// perftSlow<Us>(p, depth)
//   Inputs:  p, with p.stm == Us; depth >= 0.
//   Returns: perft(depth) of p, counted one leaf at a time.
//   Checks at every node: (1) legalMoves() generates exactly as many moves as it counts;
//            (2) the keys makeMove() updates incrementally equal keys computed from
//            scratch; (3) no generated move leaves the mover's king attacked.
//   Failure modes: a failed check prints "FATAL: ..." and exits with status 2. It is
//            slow, since every node is made and checked, so the self-test uses it only up
//            to 5*10^6 nodes per case.
template <int Us>
static U64 perftSlow(const Pos& p, int depth) {
  if (depth == 0) return 1;
  MoveList ml;
  legalMoves<Us, true>(p, &ml);
  if (legalMoves<Us, false>(p, nullptr) != ml.n) {
    fprintf(stderr, "FATAL: generator/counter mismatch\n");
    exit(2);
  }
  U64 r = 0;
  for (int i = 0; i < ml.n; i++) {
    Pos c;
    makeMove<Us>(p, c, ml.m[i]);
    Pos chk = c;
    computeKeys(chk);
    if (chk.k1 != c.k1 || chk.k2 != c.k2) {
      fprintf(stderr, "FATAL: incremental key mismatch after %s\n", moveStr(ml.m[i]).c_str());
      exit(2);
    }
    if (kingAttacked(c, Us)) {
      fprintf(stderr, "FATAL: illegal move generated: %s\n", moveStr(ml.m[i]).c_str());
      exit(2);
    }
    r += perftSlow<Us ^ 1>(c, depth - 1);
  }
  return r;
}

// perftSlowAny(p, depth): perftSlow() for whichever side is to move in p.
static U64 perftSlowAny(const Pos& p, int depth) {
  return p.stm == WHITE ? perftSlow<WHITE>(p, depth) : perftSlow<BLACK>(p, depth);
}

// ---------------------------------------------------------------- split-ply frontier

// PosHash: hash for the frontier's unordered_map; k1 is already a well-mixed 64-bit key.
struct PosHash {
  size_t operator()(const Pos& p) const { return size_t(p.k1); }
};
// PosEq: exact equality of board, side to move, en passant square and castling rights.
// The keys are not compared, so a hash collision can never merge two different positions.
struct PosEq {
  bool operator()(const Pos& a, const Pos& b) const {
    return !memcmp(a.bb, b.bb, sizeof a.bb) && a.cbb[0] == b.cbb[0] && a.cbb[1] == b.cbb[1] && a.stm == b.stm &&
           a.ep == b.ep && a.castle == b.castle;
  }
};

// Frontier: the unique positions at the split ply, in the order first reached (pos), and
// the number of move sequences that reach each one (mult). index maps a position to its
// slot while enumerating and is cleared afterwards to free memory. Task i is pos[i]. The
// order depends only on the start position and the split ply, not on the seed, the
// machine or the compiler, so every process of a distributed run numbers the tasks the
// same way.
struct Frontier {
  std::vector<Pos> pos;
  std::vector<U64> mult;
  std::unordered_map<Pos, uint32_t, PosHash, PosEq> index;
};

// enumerate<Us>(p, ply, F)
//   Purpose: walks every move sequence of `ply` plies from p, depth first in move
//            generation order, and adds each final position to F. A new position is
//            appended with multiplicity 1; a repeat increments its multiplicity.
//   Inputs:  p with p.stm == Us; ply >= 0; F, the frontier being built.
//   Memory:  roughly 250 bytes per unique position (vector entries plus a map node).
//            A285874's ply 6 has 8.1 million unique positions, about 2 GB.
//   Failure modes: std::bad_alloc ends the program if the frontier does not fit in
//            memory. Not checked: more than 2^32 unique positions would overflow the
//            uint32_t index, far beyond what fits in memory anyway.
template <int Us>
static void enumerate(const Pos& p, int ply, Frontier& F) {
  if (ply == 0) {
    auto [it, inserted] = F.index.try_emplace(p, uint32_t(F.pos.size()));
    if (inserted) {
      F.pos.push_back(p);
      F.mult.push_back(1);
    } else {
      F.mult[it->second]++;
    }
    return;
  }
  MoveList ml;
  legalMoves<Us, true>(p, &ml);
  for (int i = 0; i < ml.n; i++) {
    Pos c;
    makeMove<Us>(p, c, ml.m[i]);
    enumerate<Us ^ 1>(c, ply - 1, F);
  }
}

// ---------------------------------------------------------------- parallel driver

// u128str(v): v in decimal. printf has no format for unsigned __int128.
static std::string u128str(U128 v) {
  if (v == 0) return "0";
  std::string s;
  while (v) {
    s += char('0' + int(v % 10));
    v /= 10;
  }
  std::reverse(s.begin(), s.end());
  return s;
}

// now(): a monotonic clock in seconds, for elapsed times and ETAs.
static double now() {
  using namespace std::chrono;
  return duration<double>(steady_clock::now().time_since_epoch()).count();
}

// Job: the state shared by the worker threads of one runPerft() call.
//   pos:       the task positions (the frontier).
//   depth:     plies to count from each task position.
//   tt, ttMin: as for perft().
//   result[i]: perft(depth) of task i, valid once done[i] is set.
//   done[i]:   set with release ordering after result[i] is written; the checkpoint
//              writer reads it with acquire ordering.
//   next:      the position in `order` of the next task to claim.
//   completed: tasks of `order` finished so far, including those resumed from a checkpoint.
//   order:     the task indices this process computes, in this order.
struct Job {
  const std::vector<Pos>* pos = nullptr;
  int depth = 0, ttMin = 2;
  TT* tt = nullptr;
  std::vector<U64> result;
  std::unique_ptr<std::atomic<uint8_t>[]> done;
  std::atomic<size_t> next{0}, completed{0};
  std::vector<size_t> order;  // the task indices this process computes, in this order
};

// workerMain(arg)
//   Purpose: body of each worker thread; arg is the Job. Claims tasks in `order` with an
//            atomic counter, so each task goes to exactly one thread. Skips tasks resumed
//            from a checkpoint, computes the others, records each result and marks it
//            done. Returns when the list is exhausted.
//   Failure modes: none reported. A crash ends the whole process, and the checkpoint keeps
//            what was finished.
static void* workerMain(void* arg) {
  Job* j = static_cast<Job*>(arg);
  for (;;) {
    const size_t k = j->next.fetch_add(1);
    if (k >= j->order.size()) break;
    const size_t i = j->order[k];
    if (j->done[i].load(std::memory_order_acquire)) continue;
    j->result[i] = perftAny((*j->pos)[i], j->depth, j->tt, j->ttMin);
    j->done[i].store(1, std::memory_order_release);
    j->completed.fetch_add(1);
  }
  return nullptr;
}

// RunCfg: options of one runPerft() or mergeRuns() call.
//   split:       the split ply; -1 chooses automatically (see effectiveSplit()).
//   threads:     worker threads; 0 means one per hardware thread.
//   ttMin:       smallest depth stored in the table (--ttmin).
//   reportEvery: seconds between progress lines and checkpoint flushes (--report).
//   quiet:       no progress output (self-test, --divide).
//   ckpt:        checkpoint file, or empty for none.
//   fen, seed:   recorded in the checkpoint header, so a checkpoint only matches its run.
//   ranges, reverse: see below.
struct RunCfg {
  int split = -1, threads = 0, ttMin = 2;
  double reportEvery = 10;
  bool quiet = false;
  std::string ckpt, fen;
  U64 seed = 1;
  // A partial run (one machine's share of a distributed run) computes only these task
  // ranges [first, second), in the order listed; --reverse walks the list backwards.
  std::vector<std::pair<size_t, size_t>> ranges;
  bool reverse = false;
};

// effectiveSplit(cfg, depth)
//   Returns: the split ply actually used: cfg.split if set, otherwise depth - 6 clamped to
//            0..6; never more than depth - 1, so each task has at least one ply to count.
//            Split 0 means a single task, the root itself.
static int effectiveSplit(const RunCfg& cfg, int depth) {
  const int split = cfg.split >= 0 ? cfg.split : std::clamp(depth - 6, 0, 6);
  return std::min(split, depth - 1);
}

// ckptHeader(cfg, depth, split)
//   Returns: the first line of a checkpoint file. It records everything that determines
//            the task list and the keys (FEN, depth, split ply, seed), so a checkpoint can
//            only be resumed or merged into the run that wrote it. The table size, ttMin
//            and thread count do not change results and are not recorded.
static std::string ckptHeader(const RunCfg& cfg, int depth, int split) {
  return "# fen=" + cfg.fen + " depth=" + std::to_string(depth) + " split=" + std::to_string(split) +
         " seed=" + std::to_string(cfg.seed);
}

// buildFrontier(root, split, F)
//   Purpose: fills F with the unique positions `split` plies after root and their
//            multiplicities, then frees the lookup map. Deterministic: every machine gets
//            the same task list for the same root and split ply.
//   Failure modes: as for enumerate() (out of memory).
static void buildFrontier(const Pos& root, int split, Frontier& F) {
  if (root.stm == WHITE) enumerate<WHITE>(root, split, F);
  else enumerate<BLACK>(root, split, F);
  F.index.clear();
}

// Reads checkpoint lines "index key1 count" after the header. A final line without its
// newline (a write cut short by a crash) is ignored rather than parsed as a shorter number;
// *good is set to the byte offset just past the last complete line. Returns false on a
// malformed line or when onEntry rejects an entry.
//
// readCkptEntries(in, good, onEntry)
//   Inputs:  in, a checkpoint file positioned just after its header line; onEntry, called
//            as onEntry(index, key1, count) for each line, returning false to reject it.
//   Output:  *good, the byte offset just past the last complete line read, where
//            appending can safely resume.
//   Returns: true if every complete line parsed and was accepted.
//   Failure modes: a malformed line (bad number, trailing text, empty line) is reported
//            on stderr and returns false. A line longer than 255 bytes is read in pieces,
//            and its first piece has no newline, so it is handled like an incomplete final
//            line: reading stops there and later lines are ignored. Tasks are then
//            recomputed, never miscounted. Not handled: a NUL byte at the start of a line.
template <class F>
static bool readCkptEntries(FILE* in, long* good, F&& onEntry) {
  char line[256];
  *good = ftell(in);
  while (fgets(line, sizeof line, in)) {
    const size_t len = strlen(line);
    if (line[len - 1] != '\n') {
      fprintf(stderr, "ignoring incomplete final checkpoint line\n");
      break;
    }
    size_t i;
    U64 k, c;
    char extra;
    if (sscanf(line, "%zu %" SCNx64 " %" SCNu64 " %c", &i, &k, &c, &extra) != 3) {
      fprintf(stderr, "malformed checkpoint line: %s", line);
      return false;
    }
    if (!onEntry(i, k, c)) return false;
    *good = ftell(in);
  }
  return true;
}

// Returns perft(depth), or with cfg.ranges set, the partial sum over those tasks (and
// sets *partial).
//
// runPerft(root, depth, tt, cfg, partial)
//   Inputs:  root and depth: the start position and number of plies (depth 0 returns 1).
//            tt: the shared table or nullptr. cfg: see RunCfg. partial: if not null, set
//            to true when this process computes only some of the tasks.
//   Returns: the sum over this process's tasks of mult[i] * perft(depth - split), in 128
//            bits. That is perft(depth) itself unless cfg.ranges selects a subset.
//   Steps:   1. Build the frontier at the split ply.
//            2. List this process's tasks: all of them, or cfg.ranges in the order given.
//               Duplicates and indices past the end are dropped, and --reverse reverses
//               the list.
//            3. With a checkpoint: check its header, read back finished tasks (each key
//               re-verified against its task), cut off a partial last line, and append
//               from there. Without one, create it with its header.
//            4. Start the workers with 64 MB stacks. Every cfg.reportEvery seconds, append
//               newly finished tasks to the checkpoint (fsync'd) and print progress with an
//               ETA.
//            5. Join the workers, flush the checkpoint and sum.
//   Checkpoint format: the header line (ckptHeader()), then one line per finished task:
//            "index key1-in-hex count".
//   Failure modes: exits with status 1 if the checkpoint cannot be read, created or
//            appended to, if its header does not match this run, on a malformed or
//            mismatching entry, on a failed truncate, or if a worker thread cannot be
//            created. An existing checkpoint is never overwritten: a new file is created
//            only when none exists. The ETA assumes every task costs the same. They do not
//            (see README), so early ETAs can be far off.
static U128 runPerft(const Pos& root, int depth, TT* tt, const RunCfg& cfg, bool* partial = nullptr) {
  if (depth == 0) return 1;
  const int split = effectiveSplit(cfg, depth);
  const double t0 = now();

  Frontier F;
  buildFrontier(root, split, F);
  const size_t N = F.pos.size();

  U128 paths = 0;
  for (U64 m : F.mult) paths += m;
  if (!cfg.quiet)
    printf("split ply %d: %zu unique positions (%s paths), %.1fs\n", split, N, u128str(paths).c_str(), now() - t0);

  Job job;
  job.pos = &F.pos;
  job.depth = depth - split;
  job.tt = tt;
  job.ttMin = cfg.ttMin;
  job.result.assign(N, 0);
  job.done.reset(new std::atomic<uint8_t>[N]);
  for (size_t i = 0; i < N; i++) job.done[i].store(0);
  {  // this process's task list, in order, without duplicates
    std::vector<uint8_t> listed(N, 0);
    auto add = [&](size_t a, size_t b) {
      for (size_t i = a; i < std::min(b, N); i++)
        if (!listed[i]) {
          listed[i] = 1;
          job.order.push_back(i);
        }
    };
    if (cfg.ranges.empty()) add(0, N);
    for (const auto& r : cfg.ranges) add(r.first, r.second);
    if (cfg.reverse) std::reverse(job.order.begin(), job.order.end());
  }
  const size_t want = job.order.size();
  if (partial) *partial = want < N;
  if (!cfg.quiet && (want < N || cfg.reverse))
    printf("computing %zu of %zu tasks%s\n", want, N, cfg.reverse ? ", in reverse order" : "");

  // Resume from checkpoint: lines "index key1 count", key1 re-verified against the task.
  std::vector<uint8_t> written(N, 0);  // tasks already present in the checkpoint file
  FILE* ck = nullptr;
  const std::string header = ckptHeader(cfg, depth, split);
  if (!cfg.ckpt.empty()) {
    size_t resumed = 0;
    if (FILE* in = fopen(cfg.ckpt.c_str(), "r")) {
      char line[1024];
      if (!fgets(line, sizeof line, in) || std::string(line) != header + "\n") {
        fprintf(stderr, "checkpoint %s does not match this run\n", cfg.ckpt.c_str());
        exit(1);
      }
      long good;
      const bool ok = readCkptEntries(in, &good, [&](size_t i, U64 k, U64 c) {
        if (i >= N || F.pos[i].k1 != k) {
          fprintf(stderr, "checkpoint entry %zu does not match task list\n", i);
          return false;
        }
        job.result[i] = c;
        job.done[i].store(1);
        written[i] = 1;
        resumed++;
        return true;
      });
      fclose(in);
      if (!ok) exit(1);
      if (truncate(cfg.ckpt.c_str(), good) != 0) {  // drop any partial final line before appending
        perror(cfg.ckpt.c_str());
        exit(1);
      }
      ck = fopen(cfg.ckpt.c_str(), "a");
    } else if (errno == ENOENT) {  // no checkpoint yet: start one
      ck = fopen(cfg.ckpt.c_str(), "w");
      if (ck) {
        fprintf(ck, "%s\n", header.c_str());
        fflush(ck);
      }
    }
    if (!ck) {  // unreadable, or cannot be created or appended to
      perror(cfg.ckpt.c_str());
      exit(1);
    }
    job.completed = 0;
    for (size_t i : job.order) job.completed += job.done[i].load();
    if (resumed && !cfg.quiet)
      printf("resumed %zu entries (%zu of this process's %zu tasks) from %s\n", resumed, job.completed.load(), want,
             cfg.ckpt.c_str());
  }

  const int T = cfg.threads > 0 ? cfg.threads : int(std::thread::hardware_concurrency());
  std::vector<pthread_t> th(T);
  pthread_attr_t attr;
  pthread_attr_init(&attr);
  pthread_attr_setstacksize(&attr, 64 << 20);
  for (int i = 0; i < T; i++)
    if (const int rc = pthread_create(&th[i], &attr, workerMain, &job)) {
      fprintf(stderr, "cannot create worker thread %d: %s\n", i + 1, strerror(rc));
      exit(1);
    }

  const double t1 = now();
  double lastReport = t1;
  // flushCkpt(): appends every task finished since the last flush, then flushes and fsyncs
  // the file so a crash loses at most one report interval of work.
  auto flushCkpt = [&] {
    if (!ck) return;
    for (size_t i = 0; i < N; i++)
      if (!written[i] && job.done[i].load(std::memory_order_acquire)) {
        fprintf(ck, "%zu %" PRIx64 " %" PRIu64 "\n", i, F.pos[i].k1, job.result[i]);
        written[i] = 1;
      }
    fflush(ck);
    fsync(fileno(ck));
  };
  while (job.completed.load() < want) {
    usleep(200000);
    const double t = now();
    if (t - lastReport >= cfg.reportEvery) {
      lastReport = t;
      flushCkpt();
      if (!cfg.quiet) {
        const size_t c = job.completed.load();
        printf("  %zu/%zu tasks (%.2f%%)  %.0fs elapsed  ETA %.0fs\n", c, want, 100.0 * c / want, t - t0,
               c ? (t - t1) * (want - c) / c : 0.0);
        fflush(stdout);
      }
    }
  }
  for (int i = 0; i < T; i++) pthread_join(th[i], nullptr);
  flushCkpt();
  if (ck) fclose(ck);

  U128 total = 0;
  for (size_t i : job.order) total += U128(F.mult[i]) * job.result[i];
  return total;
}

// Combines checkpoint files written by several processes (e.g. on different machines)
// for the same run. Every entry's key is re-verified against the task list, a task
// computed by more than one process must give the same count, and every task must be
// present before the total is printed.
//
// mergeRuns(root, depth, cfg, files)
//   Inputs:  root, depth, cfg.split, cfg.fen and cfg.seed identify the run and must match
//            the checkpoints' header. files: the checkpoint files, in any order.
//   Output:  prints each file's entry count, then "merged ...; N computed twice, all
//            agreeing" and "perft(depth) = total".
//   Returns: 0 on success. 1 if a file is missing or belongs to another run, an entry
//            does not match its task, two files disagree on a task ("CONFLICT ..."), or
//            any task is missing ("incomplete: ...").
//   Reads checkpoints only: no table is allocated and nothing is computed, so it runs
//   in seconds on any machine.
static int mergeRuns(const Pos& root, int depth, const RunCfg& cfg, const std::vector<std::string>& files) {
  const int split = effectiveSplit(cfg, depth);
  Frontier F;
  buildFrontier(root, split, F);
  const size_t N = F.pos.size();
  const std::string header = ckptHeader(cfg, depth, split);
  std::vector<U64> result(N, 0);
  std::vector<uint8_t> have(N, 0);
  size_t overlap = 0;
  for (const std::string& f : files) {
    FILE* in = fopen(f.c_str(), "r");
    char line[1024];
    if (!in || !fgets(line, sizeof line, in) || std::string(line) != header + "\n") {
      fprintf(stderr, "%s: missing or not a checkpoint of this run\n", f.c_str());
      return 1;
    }
    size_t entries = 0;
    long good;
    const bool ok = readCkptEntries(in, &good, [&](size_t i, U64 k, U64 c) {
      if (i >= N || F.pos[i].k1 != k) {
        fprintf(stderr, "%s: entry %zu does not match the task list\n", f.c_str(), i);
        return false;
      }
      if (have[i]) {
        if (result[i] != c) {
          fprintf(stderr, "CONFLICT at task %zu: %" PRIu64 " vs %" PRIu64 " (%s)\n", i, result[i], c, f.c_str());
          return false;
        }
        overlap++;
      }
      result[i] = c;
      have[i] = 1;
      entries++;
      return true;
    });
    fclose(in);
    if (!ok) return 1;
    printf("%s: %zu entries\n", f.c_str(), entries);
  }
  size_t missing = 0, first = N;
  for (size_t i = 0; i < N; i++)
    if (!have[i]) {
      missing++;
      first = std::min(first, i);
    }
  if (missing) {
    printf("incomplete: %zu of %zu tasks missing (first: %zu)\n", missing, N, first);
    return 1;
  }
  U128 total = 0;
  for (size_t i = 0; i < N; i++) total += U128(F.mult[i]) * result[i];
  printf("merged %zu tasks from %zu files; %zu computed twice, all agreeing\n", N, files.size(), overlap);
  printf("perft(%d) = %s\n", depth, u128str(total).c_str());
  return 0;
}

// ---------------------------------------------------------------- self-test

// A test position: a name, a FEN, and the known counts expect[d] = perft(d), d = 0, 1, ...
struct Case {
  const char* name;
  const char* fen;
  std::vector<U64> expect;  // expect[d] = perft(d)
};

static const char* const FEN_START = "rnbqkbnr/pppppppp/8/8/8/8/PPPPPPPP/RNBQKBNR w KQkq - 0 1";

// The seven start positions that --variant selects (by the first word of the name), with
// every term published in OEIS as of Oct 2026. A285877 a(6) and a(7) are the corrected
// values; until Oct 06 2026 OEIS had 8509434855 and 390020597683, produced by a castling
// bug in Chesspresso. The self-test checks only terms up to --max (default 3*10^11), so
// the large recent terms run only when asked for.
static const std::vector<Case> kVariants = {
    {"std (A048987)", FEN_START,
     {1, 20, 400, 8902, 197281, 4865609, 119060324, 3195901860ULL, 84998978956ULL, 2439530234167ULL,
      69352859712417ULL, 2097651003696806ULL, 62854969236701747ULL, 1981066775000396239ULL}},
    {"noqueens (A285873)", "rnb1kbnr/pppppppp/8/8/8/8/PPPPPPPP/RNB1KBNR w KQkq - 0 1",
     {1, 21, 441, 9872, 220447, 5247292, 124278971, 3113440755ULL, 77520962327ULL, 2024021927610ULL,
      52504446988449ULL, 1417924743230683ULL, 38045182847789814ULL}},
    {"norooks (A285874)", "1nbqkbn1/pppppppp/8/8/8/8/PPPPPPPP/1NBQKBN1 w - - 0 1",
     {1, 20, 400, 8702, 188473, 4505624, 106770421, 2770746488ULL, 71151220765ULL, 1969755500063ULL,
      53938077183794ULL, 1568917594686774ULL, 45144112430506979ULL, 1363086189786054605ULL}},
    {"noknights (A285875)", "r1bqkb1r/pppppppp/8/8/8/8/PPPPPPPP/R1BQKB1R w KQkq - 0 1",
     {1, 18, 324, 6572, 132640, 3030492, 68633066, 1733220521ULL, 43321058602ULL, 1182486223832ULL,
      31936882857782ULL, 924460957058722ULL, 26485630391196432ULL}},
    {"nobishops (A285876)", "rn1qk1nr/pppppppp/8/8/8/8/PPPPPPPP/RN1QK1NR w KQkq - 0 1",
     {1, 22, 484, 11248, 260904, 6434922, 158069690, 4126252938ULL, 107097735673ULL, 2940365284820ULL,
      80165663096785ULL, 2297455042438951ULL, 65331730056646121ULL}},
    {"nopawns (A285877)", "rnbqkbnr/8/8/8/8/8/8/RNBQKBNR w KQkq - 0 1",
     {1, 50, 2125, 96062, 4200525, 191462298, 8509434052ULL, 390020558283ULL, 17528222547068ULL,
      806635564568344ULL, 36538968387272899ULL}},
    {"pawnsking (A285878)", "4k3/pppppppp/8/8/8/8/PPPPPPPP/4K3 w - - 0 1",
     {1, 18, 324, 5658, 98766, 1683597, 28677387, 479763588ULL, 8014917042ULL, 132060434889ULL,
      2170519816231ULL, 35270612954472ULL, 570918858679054ULL, 9146467706177090ULL}},
};

// Standard perft test positions from the Chess Programming Wiki ("Perft Results"):
// position 2 ("kiwipete"), 3, 4, 4 mirrored, 5 and 6. Between them they exercise castling
// through and out of attack, en passant (including the horizontal pin in position 3),
// promotions, and check evasions far more than any start position does.
static const std::vector<Case> kSuite = {
    {"kiwipete", "r3k2r/p1ppqpb1/bn2pnp1/3PN3/1p2P3/2N2Q1p/PPPBBPPP/R3K2R w KQkq - 0 1",
     {1, 48, 2039, 97862, 4085603, 193690690, 8031647685ULL}},
    {"cpw3", "8/2p5/3p4/KP5r/1R3p1k/8/4P1P1/8 w - - 0 1",
     {1, 14, 191, 2812, 43238, 674624, 11030083, 178633661, 3009794393ULL}},
    {"cpw4", "r3k2r/Pppp1ppp/1b3nbN/nP6/BBP1P3/q4N2/Pp1P2PP/R2Q1RK1 w kq - 0 1",
     {1, 6, 264, 9467, 422333, 15833292, 706045033}},
    {"cpw4m", "r2q1rk1/pP1p2pp/Q4n2/bbp1p3/Np6/1B3NBn/pPPP1PPP/R3K2R b KQ - 0 1",
     {1, 6, 264, 9467, 422333, 15833292, 706045033}},
    {"cpw5", "rnbq1k1r/pp1Pbppp/2p5/8/2B5/8/PPP1NnPP/RNBQK2R w KQ - 1 8", {1, 44, 1486, 62379, 2103487, 89941194}},
    {"cpw6", "r4rk1/1pp1qppp/p1np1n2/2b1p1B1/2B1P1b1/P1NP1N2/1PP1QPPP/R4RK1 w - - 0 10",
     {1, 46, 2079, 89890, 3894594, 164075551, 6923051137ULL, 287188994746ULL}},
};

// selfTest(tt, threads, maxNodes)
//   Purpose: checks the program against known counts. For each case of kSuite, then
//            kVariants, and each depth whose expected count is at most maxNodes, it runs
//            up to three independent checks: perftSlow() if at most 5*10^6 nodes,
//            runPerft() without the table if at most 2*10^9, and runPerft() with the
//            table (always). The three share the move generator but not the counting
//            method or the table.
//   Inputs:  tt, the table (or nullptr with --notable); threads; maxNodes (--max).
//   Output:  one line per check, "ok" or "FAIL" with the expected value, then a summary.
//   Returns: 0 if every check passed, 1 if any failed or a FEN did not parse. perftSlow()
//            exits with status 2 on an internal inconsistency.
static int selfTest(TT* tt, int threads, U64 maxNodes) {
  printf("build: %s\n", BUILD_ID);
  int fails = 0;
  RunCfg cfg;
  cfg.threads = threads;
  cfg.quiet = true;
  auto check = [&](const char* what, const char* name, int d, U128 got, U64 want) {  // print one result
    const bool ok = got == U128(want);
    if (!ok) fails++;
    printf("  %-5s %-20s d=%-2d %s %22s%s\n", ok ? "ok" : "FAIL", name, d, what, u128str(got).c_str(),
           ok ? "" : ("  expected " + std::to_string(want)).c_str());
    fflush(stdout);
  };
  for (const auto* list : {&kSuite, &kVariants}) {
    for (const Case& c : *list) {
      Pos p;
      if (!parseFen(c.fen, p)) {
        printf("bad fen %s\n", c.fen);
        return 1;
      }
      for (int d = 1; d < int(c.expect.size()); d++) {
        const U64 want = c.expect[d];
        if (want > maxNodes) break;
        if (want <= 5000000) check("slow", c.name, d, perftSlowAny(p, d), want);
        if (want <= 2000000000ULL) {
          cfg.split = -1;
          check("noTT", c.name, d, runPerft(p, d, nullptr, cfg), want);
        }
        check("TT  ", c.name, d, runPerft(p, d, tt, cfg), want);
      }
    }
  }
  printf(fails ? "SELF-TEST FAILED: %d failures\n" : "SELF-TEST PASSED\n", fails);
  return fails ? 1 : 0;
}

// ---------------------------------------------------------------- main

// usage(): prints the command-line summary to stdout.
static void usage() {
  printf(
      "usage: perft [--variant NAME | --fen FEN] --depth N [--to M] [options]\n"
      "       perft --test [--max NODES]\n"
      "variants: std noqueens norooks noknights nobishops nopawns pawnsking\n"
      "options: --threads T  --hash MB  --split K  --ttmin D  --seed S  --notable\n"
      "         --ckpt FILE  --divide  --report SECONDS\n"
      "distributed runs: --range A:B (only tasks A..B-1)  --tasks FILE (lines 'A B')\n"
      "                  --reverse (walk this process's tasks from the end)\n"
      "                  --merge CKPT1,CKPT2,... (combine checkpoints of one run)\n");
}

// main(argc, argv)
//   Purpose: parses the command line, builds the tables, the Zobrist keys and the hash
//            table, then runs one of four modes:
//              --test          the self-test (selfTest())
//              --merge FILES   combine the checkpoints of a distributed run (mergeRuns());
//                              no hash table is allocated
//              --divide        perft(depth - 1) after each legal first move, then the total
//              otherwise       perft(depth), or each depth from --depth to --to
//   Options:   --variant NAME or --fen FEN: the start position (default: standard chess).
//              --depth N, --to M. --hash MB: table size (default 1024). --notable: no
//              table. --threads T (default: all hardware threads). --split K (default:
//              depth - 6, clamped to 0..6). --ttmin D (default 2). --seed S (default 1).
//              --ckpt FILE (with --to, one file per depth, FILE.dN). --report SECONDS
//              between progress lines and checkpoint flushes (default 10). --range A:B,
//              --tasks FILE, --reverse: this process's share of a distributed run; a task
//              file has one "first last+1" range per line, and blank lines are ignored.
//              --max NODES: largest count the self-test checks (default 3*10^11).
//   Output:   a header (build, FEN, threads, table size, seed, ttmin; on Linux, the huge
//              page count), progress lines, then "perft(N) = X (seconds, leaves/s)" or,
//              for a partial run, "partial sum X over this process's tasks".
//   Exit status: 0 on success. 1 for bad usage, an unknown variant, a bad FEN, a task
//              file that is unreadable, empty or has a malformed line (reported with its
//              line number), a failed merge, a checkpoint or thread error, or a self-test
//              failure. 2 if perftSlow() finds an internal inconsistency.
//   Failure modes: numeric options are parsed with std::stoi, stoull and stod, which throw
//              on non-numbers and so end the program with an uncaught exception. --divide
//              ignores --ckpt. An oversized --hash is not checked against free memory (see
//              TT::init()).
int main(int argc, char** argv) {
  initTables();
  std::string fen = FEN_START;
  int depth = -1, depthTo = -1, threads = 0, split = -1, ttMin = 2;
  size_t hashMB = 1024;
  U64 seed = 1, maxNodes = 300000000000ULL;
  bool test = false, noTable = false, divide = false;
  double report = 10;
  std::string ckpt;
  std::vector<std::pair<size_t, size_t>> ranges;
  bool reverse = false;
  std::vector<std::string> mergeFiles;
  for (int i = 1; i < argc; i++) {
    const std::string a = argv[i];
    auto val = [&]() -> std::string {  // the option's argument; usage and exit if missing
      if (i + 1 >= argc) {
        usage();
        exit(1);
      }
      return argv[++i];
    };
    if (a == "--fen") fen = val();
    else if (a == "--variant") {
      const std::string v = val();
      bool found = false;
      for (const Case& c : kVariants)
        if (std::string(c.name).rfind(v + " ", 0) == 0) {
          fen = c.fen;
          found = true;
        }
      if (!found) {
        fprintf(stderr, "unknown variant %s\n", v.c_str());
        return 1;
      }
    } else if (a == "--depth") depth = std::stoi(val());
    else if (a == "--to") depthTo = std::stoi(val());
    else if (a == "--threads") threads = std::stoi(val());
    else if (a == "--hash") hashMB = std::stoull(val());
    else if (a == "--split") split = std::stoi(val());
    else if (a == "--ttmin") ttMin = std::stoi(val());
    else if (a == "--seed") seed = std::stoull(val());
    else if (a == "--max") maxNodes = std::stoull(val());
    else if (a == "--ckpt") ckpt = val();
    else if (a == "--report") report = std::stod(val());
    else if (a == "--notable") noTable = true;
    else if (a == "--reverse") reverse = true;
    else if (a == "--range") {  // "A:B" = tasks A..B-1; "A" or "A:" = from A to the end
      const std::string r = val();
      const size_t c = r.find(':');
      size_t hi = SIZE_MAX;
      if (c != std::string::npos && c + 1 < r.size()) hi = std::stoull(r.substr(c + 1));
      ranges.emplace_back(std::stoull(r.substr(0, c)), hi);
    } else if (a == "--tasks") {  // one "first last+1" range per line; blank lines are skipped
      const std::string f = val();
      FILE* in = fopen(f.c_str(), "r");
      if (!in) {
        perror(f.c_str());
        return 1;
      }
      const size_t before = ranges.size();
      char line[256];
      for (int ln = 1; fgets(line, sizeof line, in); ln++) {
        size_t lo, hi;
        char extra;
        const int got = sscanf(line, "%zu %zu %c", &lo, &hi, &extra);
        if (got == EOF) continue;  // blank line
        if (got != 2 || lo >= hi) {
          line[strcspn(line, "\n")] = 0;
          fprintf(stderr, "%s:%d: expected a range 'first last+1', got '%s'\n", f.c_str(), ln, line);
          fclose(in);
          return 1;
        }
        ranges.emplace_back(lo, hi);
      }
      fclose(in);
      if (ranges.size() == before) {
        fprintf(stderr, "%s: no ranges\n", f.c_str());
        return 1;
      }
    } else if (a == "--merge") {
      std::string m = val();
      for (size_t c; (c = m.find(',')) != std::string::npos; m = m.substr(c + 1)) mergeFiles.push_back(m.substr(0, c));
      mergeFiles.push_back(m);
    }
    else if (a == "--divide") divide = true;
    else if (a == "--test") test = true;
    else {
      usage();
      return 1;
    }
  }
  initZobrist(seed);

  TT table;
  TT* tt = nullptr;
  if (!noTable && mergeFiles.empty()) {
    table.init(hashMB << 20);
    tt = &table;
  }
  if (tt && TT::hugePagesMB() >= 0) printf("huge pages: %ld of %zu MB\n", TT::hugePagesMB(), table.bytes >> 20);
  if (test) return selfTest(tt, threads, maxNodes);
  if (depth < 0) {
    usage();
    return 1;
  }
  Pos root;
  if (!parseFen(fen, root)) {
    fprintf(stderr, "bad FEN\n");
    return 1;
  }
  printf("build: %s\nfen: %s\nthreads: %d  table: %s  seed: %" PRIu64 "  ttmin: %d\n", BUILD_ID, fen.c_str(),
         threads > 0 ? threads : int(std::thread::hardware_concurrency()),
         tt ? (std::to_string(table.bytes >> 20) + " MB").c_str() : "off", seed, ttMin);
  fflush(stdout);

  RunCfg cfg;
  cfg.split = split;
  cfg.threads = threads;
  cfg.ttMin = ttMin;
  cfg.reportEvery = report;
  cfg.fen = fen;
  cfg.seed = seed;
  cfg.ranges = ranges;
  cfg.reverse = reverse;
  if (!mergeFiles.empty()) return mergeRuns(root, depth, cfg, mergeFiles);
  if (divide) {  // one runPerft per first move; no checkpoint
    MoveList ml;
    if (root.stm == WHITE) legalMoves<WHITE, true>(root, &ml);
    else legalMoves<BLACK, true>(root, &ml);
    cfg.quiet = true;
    U128 total = 0;
    for (int i = 0; i < ml.n; i++) {
      Pos c;
      if (root.stm == WHITE) makeMove<WHITE>(root, c, ml.m[i]);
      else makeMove<BLACK>(root, c, ml.m[i]);
      const U128 r = depth > 0 ? runPerft(c, depth - 1, tt, cfg) : 1;
      total += r;
      printf("%s: %s\n", moveStr(ml.m[i]).c_str(), u128str(r).c_str());
      fflush(stdout);
    }
    printf("total: %s\n", u128str(total).c_str());
    return 0;
  }
  for (int d = depth; d <= std::max(depth, depthTo); d++) {  // the table carries over between depths
    RunCfg c = cfg;
    if (!ckpt.empty()) c.ckpt = depthTo > depth ? ckpt + ".d" + std::to_string(d) : ckpt;
    const double t0 = now();
    bool partial = false;
    const U128 r = runPerft(root, d, tt, c, &partial);
    const double dt = now() - t0;
    if (partial)
      printf("partial sum %s over this process's tasks (%.2fs); combine checkpoints with --merge\n",
             u128str(r).c_str(), dt);
    else
      printf("perft(%d) = %s   (%.2fs, %.3g leaves/s)\n", d, u128str(r).c_str(), dt, double(r) / std::max(dt, 1e-9));
    fflush(stdout);
  }
  return 0;
}
