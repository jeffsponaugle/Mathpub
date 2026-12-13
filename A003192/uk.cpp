// uk.cpp -- exact length of the longest uncrossed knight's path (or closed tour)
// on a rectangular board.  OEIS A003192 (paths, n X n), A157416 (closed tours).
//
// Author:  _Your Name_, November 2026.
//
// Build:   c++ -O3 -std=c++17 -o uk uk.cpp -lpthread             (up to 13 columns)
//          c++ -O3 -std=c++17 -DWIDE -o uk14 uk.cpp -lpthread     (14 columns)
//
// Usage:   ./uk COLS ROWS[,ROWS...] [open|closed] [options]       (no arguments: list of options)
//          ./uk 10 10 open -w       longest path on the 10 X 10 board, with an explicit path
//          ./uk 8 8 closed          longest closed tour on the 8 X 8 board
//          ./uk 10 10 open -T 62    is there a path with at least 62 moves?
//          ./uk 9 5,6,7,8,9 open    several heights of one width (they share most of the work)
//
// Output:  one line per board on stdout, "COLS x ROWS open: max = L ...", L = number of
//          moves.  With -w also "WITNESS COLS ROWS kind L : r,c r,c ..." (the squares of an
//          optimal path in order, as row,column counted from 0) and a diagram of the board.
//          Progress goes to stderr (-q: none).
//
// =========================================================================================
//                                  THEORY OF OPERATION
// =========================================================================================
//
//    1. The problem
//    2. Slicing the board along its rows
//    3. The state on a row line
//    4. The row step
//    5. The exact dynamic program (-full)
//    6. The relaxed problem and the bound
//    7. Bound tables, plain way: a forward and a backward pass (-slow)
//    8. Bound tables, fast way: meet in the middle (default)
//    9. Finding the maximum
//   10. The split row step
//   11. Tables, memory, disk
//   12. Recovering an optimal path
//   13. How the program checks itself
//   14. Limits
//   15. Names used in the code
//
// -----------------------------------------------------------------------------------------
// 1. The problem
// -----------------------------------------------------------------------------------------
// A knight's path on a board with N rows and M columns is a sequence of distinct squares
// in which consecutive squares are a knight's move apart.  Draw every move as the straight
// segment between the centres of its two squares.  The path is "uncrossed" if no two of
// these segments have a point in common, except that consecutive moves share the centre of
// the square between them.  Its length is the number of moves.  A003192(n) is the largest
// length on the n X n board, A157416(n) the same for closed tours (cycles).  The program
// computes both numbers for every N X M board within its limits (section 14).
//
// Rows are numbered 0..N-1 from the top and columns 0..M-1 from the left.  The method
// treats the two sides differently: M is the "width" of the dynamic program, and the cost
// grows by a constant factor with every column but only linearly with the rows.  For a
// board that is not square the shorter side should be given as COLS.
//
// -----------------------------------------------------------------------------------------
// 2. Slicing the board along its rows
// -----------------------------------------------------------------------------------------
// Put the centre of square (row r, column c) at the point x = c, y = r.  "Row line r" is the
// horizontal line y = r.  Every knight move joins two different rows, and is always looked
// at from its upper end.  From the square (r, c) there are four downward moves, numbered
// k = 0, 1, 2, 3 from left to right:
//
//          k = 0: to (r+1, c-2)                           k = 3: to (r+1, c+2)
//          k = 1: to (r+2, c-1)                           k = 2: to (r+2, c+1)
//
//      row line r   ................... (r,c) ...................
//                               .   '   /   \   '   .
//      row line r+1 ... (r+1,c-2) .... / ... \ .... (r+1,c+2) ...
//                                     /       \        (the two-row moves)
//      row line r+2 ............ (r+2,c-1) (r+2,c+1) ............
//
// The moves k = 0 and k = 3 go down one row ("one-row moves"), k = 1 and k = 2 two rows
// ("two-row moves").  A two-row move crosses the row line in between exactly half way
// between two squares: the move to (r+2, c-1) at x = c - 1/2, the move to (r+2, c+1) at
// x = c + 1/2.  The point half way between columns g and g+1 of a row line is called
// "gap g" (g = 0..M-2).  Now cut every two-row move in two at its gap point.  (This way of
// slicing the problem is due to Derek Kisman, who used it for ICPC World Finals 2018,
// problem J, "Uncrossed Knight's Tour".)
//
// After the cut every piece lies in the "strip" between two consecutive row lines r and
// r+1, and joins a point of the upper line (its source) to a point of the lower line (its
// target).  Sources and targets are squares or gaps, and there are three kinds of pieces:
// one-row moves (square to square), first halves of two-row moves (square to gap) and
// second halves (gap to square).
//
// Two straight segments that both run across the same strip have a common point if and only
// if their sources and their targets are in opposite order, or they share their source, or
// they share their target.  Pieces in different strips can meet only on a row line, and a
// piece touches a row line only at its two ends.  It follows that a set of moves in which
// no square has more than two moves is free of crossings if and only if, in every strip,
// with the pieces listed by source from left to right (the two pieces of one source square
// by target):
//
//     (a) the targets never move back to the left, and
//     (b) a target is used twice only if it is a square.
//
// Two pieces into the same square are simply two moves of the path at that square.  Two
// pieces into the same gap would be two two-row moves crossing at their midpoints: the move
// from (r, g) to (r+2, g+1), which leans to the right, and the move from (r, g+1) to
// (r+2, g), which leans to the left.  This is the only crossing that happens exactly on a
// row line, and (b) forbids it.
//
// In the program the targets on a row line are given a "virtual x":
//
//          square c  ->  3c
//          gap g     ->  3g + 1 if the move through it leans left  (it goes on to square g)
//                        3g + 2 if it leans right                  (it goes on to square g+1)
//
// and the test for (a) and (b) is: the virtual x of the targets is non-decreasing, and
// strictly increasing whenever the new target is a gap.  (The right-leaning move through
// gap g comes from square g, the left-leaning one from square g+1; they would arrive in
// this order with virtual x 3g+2 and then 3g+1 -- a step back, so the rule excludes the
// pair.  The same number is needed anyway to know where the move lands.)
//
// -----------------------------------------------------------------------------------------
// 3. The state on a row line
// -----------------------------------------------------------------------------------------
// Suppose all moves whose upper end lies in rows 0..r-1 have been chosen.  For choosing
// the remaining moves (upper end in row r or below) the following is all that matters:
//
//   * for every square of row r, how many moves arrive from above: none (the square is
//     EMPTY), one (a "strand": the path has to go on from here, or end here) or two (FULL:
//     the path has passed through, nothing more may touch the square);
//   * for every gap of row line r, whether a two-row move from row r-1 is in transit there,
//     and which way it leans.  Such a move is a strand as well;
//   * how the strands hang together above the line.  The moves chosen so far form "pieces",
//     each of them a path with two ends.  An end is either a strand on row line r, or a
//     "true endpoint": a square that is an end of the final path.  The pieces lie above the
//     line and do not cross, so the pairing of the strands is a non-crossing matching and
//     can be written with brackets: a strand is '(' if the other end of its piece is a
//     strand further to the right, ')' if it is one further to the left, and 'f' ("free")
//     if the other end is a true endpoint;
//   * the number of moves so far, which is to be maximised.
//
// An open path has two true endpoints, so at most two strands are 'f'.  Nothing else has to
// be remembered about endpoints: a piece with two true endpoints is a complete path, and
// the search never goes on after completing one.  Closed tours have no endpoints and no 'f'.
//
// A row line has P = 2M-1 "positions", alternately squares and gaps: position p is square
// p/2 if p is even and gap (p-1)/2 if p is odd.  A square takes one of 5 values (EMPTY,
// FULL, '(', ')', 'f'), a gap one of 7 (nothing, or left / right with one of the three
// labels).  A state is stored as the mixed-radix number with these digits, its "key"; a key
// fits in 64 bits up to M = 13, the -DWIDE build has 128-bit keys.  The value stored with a
// key is the largest number of moves with which the state can be reached.  The mirror image
// of the board (left <-> right) turns a state into another one with the same value; only
// the smaller of the two keys is stored (unless -nosym).
//
// -----------------------------------------------------------------------------------------
// 4. The row step
// -----------------------------------------------------------------------------------------
// One step takes a state on row line r, chooses all moves whose upper end is in row r, and
// produces states on row line r+1.  It is a depth-first search over the positions of row
// line r from left to right (struct LDFS):
//
//     gap with a strand   the second half of the two-row move is forced: it lands on square
//                         g (if it leans left) or g+1 (right) of row r+1;
//     FULL square         nothing happens;
//     EMPTY square        it stays unused, or a new piece starts here: with one move (the
//                         square is then a true endpoint -- allowed while fewer than two
//                         endpoints exist) or with two moves (the path passes through);
//     strand square       the path ends here (again a true endpoint), or goes on with one
//                         of the four moves.
//
// Every move chosen is tested against the order rule of section 2 (the search carries the
// virtual x of the last target, `last`) and against the degrees (a square of row r+1 takes
// at most two arrivals).  The connections are kept in a small table `mate`: for every
// strand end, the other end of its piece, or -1 if that is a true endpoint.  When a strand
// arrives at a square of the new row that already has an arrival, the two pieces are
// joined there, and three cases are distinguished:
//
//   * the two strands are the two ends of one piece.  That closes a cycle.  For open paths
//     the branch is dead; for closed tours it completes the tour, provided no other strand
//     is left dangling;
//   * the far ends of both pieces are true endpoints.  That completes the path, provided no
//     other strand is left dangling;
//   * otherwise the far ends become each other's mates and the search goes on.
//
// A path is also complete when its last dangling strand ends at a square of row r and the
// other end of the piece is a true endpoint.  Completed paths are reported with their
// number of moves.  A branch that reaches the end of the row becomes a state on row line
// r+1 (the labels are read off the mate table) with its number of moves.  From the last
// row no move can start, so there only completions are left.
//
// -----------------------------------------------------------------------------------------
// 5. The exact dynamic program (-full)
// -----------------------------------------------------------------------------------------
// Start with the empty state on row line 0 and apply the row step N times, keeping for
// every row line a hash table with the best count of every key ("layer").  The largest
// count of a completed path is the answer.  This is all that "-full" does, and it is the
// reference for everything else.  But the layers grow by a factor of about 12 with every
// column (largest layer: 4.3 million states for 8 X 8, 53 million for 9 X 9, 649 million
// for 10 X 10), so wider boards need pruning.
//
// -----------------------------------------------------------------------------------------
// 6. The relaxed problem and the bound
// -----------------------------------------------------------------------------------------
// Forget the brackets.  What is left of a state is its "pattern": the in-degree 0, 1 or 2
// of every square, nothing / left / right for every gap, and the number e of true endpoints
// so far (0, 1 or 2).  The row step without the mate table defines a dynamic program over
// patterns (struct RDFS, RDFS2): a strand square may end the path whenever e < 2, an EMPTY
// square may start a piece with a single move whenever e < 2, and cycles go unnoticed.  Its
// solutions are the sets of moves without crossings in which every square has no move or
// two moves, except for exactly two squares with one move (open paths) or none (closed
// tours): a path plus any number of closed loops, or just closed loops.  Every uncrossed
// path is such a set, so the optimum of this "relaxed" problem can only be larger.  And it
// is a much smaller problem: 3 values per position instead of 5 or 7, and no matching.
//
// For a pattern p on row line r let
//
//     G_r(p) = the most moves a relaxed partial solution can have above the line (moves
//              with their upper end in rows < r) if it arrives at the line as p;
//     H_r(p) = the most moves that can be added from p downwards (upper ends in rows >= r)
//              so as to finish a relaxed solution; undefined if p cannot be finished.
//
// If a state of the exact program has g moves and pattern p, every path through it has at
// most g + H_r(p) moves.  So, to answer the question "is there a path with at least T
// moves?", the exact program may throw away every state with g + H_r(p) < T, and every
// state for which H_r(p) is undefined.  Nothing is lost by that: a path with at least T
// moves has on every row line a state with g + H >= T, and the count stored for the key of
// that state is at least g.  If the pruned program completes no path with T or more moves,
// there is none.  The bound is very tight (relaxed optimum 62 against 61 on the 10 X 10
// board, 116 against 113 on 13 X 13), and only a handful of states per row survive.
//
// A pattern is called "useful for T" if G + H >= T.  The "bound tables" handed to the exact
// program contain, for every row line, the useful patterns with their H; a state whose
// pattern is not in the table is dropped at once.
//
// -----------------------------------------------------------------------------------------
// 7. Bound tables, plain way: a forward and a backward pass (-slow)
// -----------------------------------------------------------------------------------------
// relaxedForward computes all patterns of all row lines with G, in the same way as the
// exact program.  relaxedBackward then computes H from the last row line upwards: after the
// last row only the empty pattern with e = 2 is a finished solution (H = 0), and
//
//     H_r(p) = max over the successors p' of p of (moves chosen in row r) + H_{r+1}(p').
//
// This is simple and it is the reference for the bounds, but it needs every layer of the
// relaxed program in full, which becomes too much at about 11 columns.
//
// -----------------------------------------------------------------------------------------
// 8. Bound tables, fast way: meet in the middle (default)
// -----------------------------------------------------------------------------------------
// Turn the board upside down.  The moves below row line r then form the top part of a
// board, with d = N-1-r rows above the line, and the line is row line d of the flipped
// board.  Seen from there these moves arrive at the line with a pattern q of their own, and
// their number is G_d(q) -- except that the flipped top part also counts the moves in
// transit through the line, which the real top part has counted already.  Therefore
//
//     H_r(p) = max { G_{N-1-r}(q) - transit(p) : q fits p },
//
// where transit(p) is the number of gap strands of p, and q "fits" p if the two halves
// together are a relaxed solution:
//
//   * the same gaps are occupied, with left and right exchanged (a move that leans left on
//     the way down leans right on the way up);
//   * on every square of the row the two in-degrees add up to at most 2;
//   * open paths: e(p) + e(q) + (number of squares where the in-degrees add up to exactly
//     1) = 2.  Closed tours: no square adds up to 1.  (e counts the endpoints in the rows
//     strictly above the line, on either side; a square of the row itself shows its degree
//     only when the two halves are put together.)
//
// So G for depths up to about N/2 determines everything.  Let K = ceil(N/2) - 1.
//
//   Top half.  The layers F_0 .. F_K -- all patterns of row lines 0..K with their G -- are
//   computed in full by the forward step (fastTopHalf).  They do not depend on N, so one
//   computation serves a whole list of heights, and "-cache DIR" keeps them on disk.
//
//   Projections.  For a layer F_m, buildPM tabulates, for every way of occupying the gaps
//   of a row line and for s = 0, 1, 2, the largest G(q) - transit(q) among the patterns q
//   of F_m that have exactly these gaps (as seen from the other side) and e(q) <= s.  It
//   also tabulates the same maximum over all patterns that agree on the first j gaps only,
//   for every j (the tables PM[j]).  A projection is an upper bound on H for anything whose
//   gaps are known, or known in part.
//
//   Deep rows.  For the row lines k = K+1 .. N-1 only useful patterns are wanted.  They are
//   generated from the line before by the same forward step with branch and bound
//   (collectUseful; fastStep with T > 0).  While a row is expanded, three numbers bound the
//   value G + H of every pattern the current branch can end in: the moves so far, the most
//   the rest of the row can still emit, and the projection of the mirror layer F_{N-1-k}
//   for those gaps of the new row that can no longer change.  The branch is cut when their
//   sum is below T.  The first deep row starts from the complete layer F_K, each later one
//   from the candidates D_{k-1} of the row before.  No useful pattern is lost and every
//   useful pattern gets its exact G, because the best predecessor of a useful pattern is
//   useful as well.
//
//   Joins.  For each deep line k, with mirror depth m = N-1-k, joinLayers pairs the
//   candidates D_k with the patterns of F_m that fit them.  This gives H for the patterns
//   of D_k (their best partner in F_m).  As the board looks the same upside down, the same
//   pairs also give H for the patterns of F_m as patterns of row line m (their best partner
//   in D_k, which contains every partner that matters).  For odd N the middle row line K is
//   its own mirror; there F_K is joined with those of its own patterns that pass the
//   projection test.
//
// The outcome (collectUseful) is, for every row line, the list of useful patterns with G
// and H.  "-cmp" verifies that the tables made from these lists are identical, entry by
// entry, to those of the plain computation of section 7.
//
// One more fact is used.  For a useful pattern, H is simply its best partner, whatever T
// is.  So the lists for a target T contain the lists for every larger target T' (they are
// the entries with G + H >= T'), and with "-low L" the lists are built only once, for
// T = L.
//
// -----------------------------------------------------------------------------------------
// 9. Finding the maximum
// -----------------------------------------------------------------------------------------
// Default mode: for T = T0, T0-1, T0-2, ... the bound tables for T are built and the pruned
// exact program (solveLabeled) is run.  The first T for which it completes a path with at
// least T moves is the maximum, because every larger target has been refuted on the way:
// either the relaxed problem has no solution that long, or the pruned search found no path.
// T0 is N*M-1 (N*M for tours), lowered straight away to the largest target for which the
// first deep row has any candidate at all (firstTarget); no larger target can succeed.
// "-T t" answers the single question for t.
//
// -----------------------------------------------------------------------------------------
// 10. The split row step
// -----------------------------------------------------------------------------------------
// Computing the top half is nearly all of the work, and expanding each pattern by a search
// over its whole row is very redundant: at 13 columns a pattern has about 900 successors
// and every successor is reached from about 900 patterns.  The split step cuts the row in
// two at a position h.  The layer is kept sorted by key, and the positions >= h are the
// high bits of a key, so the patterns that share their right part are neighbours.  Such a
// group is handled together: first the left part of every member is expanded; the partial
// new rows this gives -- many of them coincide -- are merged, keeping the largest count for
// each; then the common right part is expanded once for every merged entry.  What the right
// part can do depends only on the partial new row (its rightmost entry gives the virtual x
// of the last target), on the number of endpoints and on the right part itself, so the
// merge loses nothing.  This does about a fifth of the work.  The older step is still
// available (-nosplit) and must produce the same layers.
//
// -----------------------------------------------------------------------------------------
// 11. Tables, memory, disk
// -----------------------------------------------------------------------------------------
//   * Table is the hash table of the exact program and of the bound tables: 64-bit keys,
//     8-bit values, open addressing with linear probing.  All threads insert at the same
//     time without locks; the only update is "insert the key if it is not there and raise
//     its value to at least v", done with compare-and-swap.
//   * RTab is the table of the relaxed program, with key (at most 56 bits) and value (8
//     bits) in one 64-bit word.  When a row is finished the table is compacted in place into
//     the layer, an array of packed entries key << 8 | G (struct Buf).
//   * A table has a fixed size.  The size of the next layer is predicted from the previous
//     ones; if a table gets fuller than its limit the whole step is repeated with a bigger
//     one (struct Guard).
//   * -cache DIR writes every top-half layer to a file with a header and a checksum, and
//     later runs read it back.  With -lowmem only the layers in use are held in memory; the
//     others, and their projection tables, are read back from DIR when they are needed.
//   * -step m does a single row step, from layer m in DIR to layer m+1, and prints the size
//     and the checksum of the new layer (nothing is searched or saved).  With -part i/n it
//     keeps only the patterns whose key hashes to part i of n (RFwdSink2): n such runs, on as
//     many machines, make one layer between them, each with about 1/n of the memory for the
//     new table, and the counts and checksums of the parts add up to those of the layer.  A
//     step at width 14 needs about 530 GB in one piece, but less than 400 GB in two parts.
//   * Big arrays are allocated with mmap (on Linux with transparent huge pages).
//
// -----------------------------------------------------------------------------------------
// 12. Recovering an optimal path
// -----------------------------------------------------------------------------------------
// The pruned program keeps its (small) layers.  For -w the function witness finds a state
// from which a path of the optimal length is completed within one row, walks back row by
// row to a predecessor that produces it with the right count, and then replays the chain of
// states from the empty board downwards, recording the moves.  printWitness strings the
// moves together into the path and prints it.
//
// -----------------------------------------------------------------------------------------
// 13. How the program checks itself
// -----------------------------------------------------------------------------------------
// Several things are implemented twice, and each pair must agree:
//
//     -full              the exact program without any pruning, against the pruned search;
//     -slow, -cmp        the plain bound computation against meet in the middle (-cmp
//                        compares the bound tables entry by entry);
//     -nosplit           the plain row step against the split step (same layers; with
//                        -cache the files can be compared by size and checksum);
//     -nosym             no mirror symmetry;
//     -T t               decisions on both sides of the optimum;
//     COLS <-> ROWS      the method treats rows and columns in completely different ways.
//
// Every optimal path printed with -w can be checked independently of all this: it is a list
// of squares.
//
// -----------------------------------------------------------------------------------------
// 14. Limits
// -----------------------------------------------------------------------------------------
//   * COLS <= 13 (the key of a state is a number below 5^M * 7^(M-1), which must fit in 64
//     bits); COLS <= 14 with -DWIDE (128-bit keys; the key of a pattern has 2(2M-1) + 2
//     bits and must fit in 56).  The -DWIDE build collects the states of the exact program
//     in per-thread maps, which is fine for the pruned search but not for big -full runs.
//   * ROWS * COLS <= 250, because move counts are kept in 8 bits.  Bounds of the top half
//     are kept in signed bytes; the program stops rather than overflow.
//   * Memory: the relaxed layers have about 6.5 times more patterns for every column -- 0.7
//     billion per layer at 12 columns, 4.6 billion at 13 (about 130 GB for the whole run),
//     about 30 billion at 14 (-lowmem and some 740 GB of disk).
//
// -----------------------------------------------------------------------------------------
// 15. Names used in the code
// -----------------------------------------------------------------------------------------
//     M, N        columns (the width of the dynamic program) and rows
//     P           2M-1, the number of positions on a row line
//     p, q        a position on the old row line r / on the new row line r+1
//     c, c2, g    a column, the column of a target square, a gap
//     k           one of the four downward moves of a square (section 2)
//     g (field)   number of moves so far            e, nends   true endpoints so far
//     last        virtual x of the last target used in the current row
//     aS, aL      a one-row / two-row move from the current row still fits on the board
//     key         a state (labeled, with brackets) or a pattern (relaxed), as a number
//     G, H        most moves above / most moves that can be added below (section 6)
//     T           the target: "is there a solution with at least T moves?"
//     K           ceil(N/2) - 1, the last row line of the top half
//     F_m, D_k    complete layer of row line m <= K; candidates of a deep row line k > K
//     PM          projection tables of a layer (section 8)
//     U           the useful patterns of every row line with G and H
// =========================================================================================

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <sys/statvfs.h>
#include <unistd.h>

// =========================================================================================
//  Basic types and global parameters
// =========================================================================================
typedef uint64_t u64;
// Keys of the labeled states: 64 bits hold up to 13 columns.  Compiled with
// -DWIDE the keys have 128 bits (14 columns; more would not fit the 56-bit keys
// of the relaxed patterns) and the labeled layers are collected in per-thread
// maps and merged, which is fine for the pruned search but too slow and too
// memory-hungry for big exhaustive (-full) runs.
#ifdef WIDE
typedef unsigned __int128 LKey;
static const int MAXM = 14;
#else
typedef u64 LKey;
static const int MAXM = 13;
#endif
// a row line has P = 2M-1 positions: squares at the even ones, gaps at the odd ones
static const int MAXP = 2 * MAXM - 1;
// M = columns (the width of the dynamic program), N = rows, P = 2M-1, NT = number of threads
static int M, N, P, NT = 1;
// CLOSED: closed tours instead of open paths.  SYM: store states and patterns only up to the
// left-right mirror image.  VERBOSE: progress report on stderr.
static bool CLOSED = false, SYM = true, VERBOSE = true;
// W[q] = weight of position q in the mixed-radix key of a labeled state (radix 5 at squares,
// 7 at gaps), i.e. the product of the radices of the positions before q.
static LKey W[MAXP + 1];
// Digits of a labeled state (kind: 0 = '(', 1 = ')', 2 = 'f'):
//     square: 0 EMPTY, 1 FULL, 2 + kind                    -> 2 '(', 3 ')', 4 'f'
//     gap:    0 nothing, 1 + 3 * (type - 1) + kind         -> 1..3 leaning left, 4..6 leaning right
// The mirror image of the board exchanges '(' with ')' and left with right; these two tables
// give the digit of the mirrored position.
static const uint8_t MSQ[5] = {0, 1, 3, 2, 4};        // mirror of square digit
static const uint8_t MGP[7] = {0, 5, 4, 6, 2, 1, 3};  // mirror of gap digit

// a condition the program cannot recover from: say why and stop
static void fatal(const char* msg) { fprintf(stderr, "FATAL: %s\n", msg); exit(9); }
// bounds are kept in signed bytes; refuse to run rather than overflow silently
static inline int8_t toI8(int v) { if (v > 127) fatal("bound value exceeds 127 (board too large for 8-bit bounds)"); return (int8_t)v; }

// wall-clock time in seconds
static double now() {
  using namespace std::chrono;
  return duration<double>(steady_clock::now().time_since_epoch()).count();
}

// The finalizer of MurmurHash3: a bijection of the 64-bit integers that spreads keys evenly.
// It is the hash function of all tables and is also used for the checksums.
static inline u64 mix(u64 x) {
  x ^= x >> 33; x *= 0xff51afd7ed558ccdULL;
  x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ULL;
  x ^= x >> 33; return x;
}

// large anonymous allocations; on Linux ask for transparent huge pages (the
// tables are accessed at random, so TLB misses would dominate otherwise)
static bool USE_THP = true;
// (The memory comes zero-filled, which the tables rely on: 0 marks an empty slot.)
static void* bigAlloc(size_t bytes) {
  void* p = mmap(nullptr, bytes, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANON, -1, 0);
  if (p == MAP_FAILED) { fprintf(stderr, "FATAL: cannot allocate %zu bytes\n", bytes); exit(1); }
#ifdef MADV_HUGEPAGE
  if (USE_THP && bytes >= ((size_t)1 << 24)) madvise(p, bytes, MADV_HUGEPAGE);
#endif
  return p;
}

// =========================================================================================
//  Hash table of the exact program, and of the bound tables
// =========================================================================================
// key (64 bits) -> value (8 bits), open addressing with linear probing, shared by all threads
// without locks.  A slot holds key + 1 (0 = empty); the value lives in a parallel array of
// bytes.  The only operation that changes the table is insertMax: put the key in if it is not
// there, and raise its value to at least v.  Keys are never removed, so a slot that has been
// claimed keeps its key for good, and readers need nothing beyond atomic loads.
//
// slot() is the "fastrange" reduction: the high 64 bits of hash * cap map the hash evenly
// onto [0, cap) for any capacity, not only powers of two.
//
// The capacity is fixed.  The callers watch how full the table gets (struct Guard below) and
// start the whole row again with a bigger table if necessary.
struct Table {
  size_t cap = 0;
  std::atomic<u64>* keys = nullptr;
  std::atomic<uint8_t>* vals = nullptr;
  inline size_t slot(u64 key) const { return (size_t)(((unsigned __int128)mix(key) * cap) >> 64); }
  void alloc(size_t c) {
    cap = c;
    keys = (std::atomic<u64>*)bigAlloc(cap * 8);
    vals = (std::atomic<uint8_t>*)bigAlloc(cap);
  }
  void release() {
    if (keys) { munmap((void*)keys, cap * 8); munmap((void*)vals, cap); }
    keys = nullptr; vals = nullptr; cap = 0;
  }
  // raise the value of slot h to at least v (compare-and-swap until it is large enough)
  inline void upd(size_t h, uint8_t v) {
    uint8_t o = vals[h].load(std::memory_order_relaxed);
    while (o < v && !vals[h].compare_exchange_weak(o, v, std::memory_order_relaxed)) {}
  }
  inline int insertMax(u64 key, uint8_t v) {   // 1 if key is new
    u64 k1 = key + 1; size_t h = slot(key);
    // Walk from the home slot.  Either the key is found, or an empty slot is claimed for it with a
    // compare-and-swap.  If another thread claimed that slot in the meantime, it may have done so
    // for the same key (then just raise the value); otherwise move on to the next slot.
    for (;;) {
      u64 cur = keys[h].load(std::memory_order_relaxed);
      if (cur == k1) { upd(h, v); return 0; }
      if (cur == 0) {
        u64 exp = 0;
        if (keys[h].compare_exchange_strong(exp, k1, std::memory_order_relaxed)) { upd(h, v); return 1; }
        if (exp == k1) { upd(h, v); return 0; }
      }
      if (++h == cap) h = 0;
    }
  }
  inline int lookup(u64 key) const {           // value or -1
    u64 k1 = key + 1; size_t h = slot(key);
    for (;;) {
      u64 cur = keys[h].load(std::memory_order_relaxed);
      if (cur == k1) return vals[h].load(std::memory_order_relaxed);
      if (cur == 0) return -1;
      if (++h == cap) h = 0;
    }
  }
};

// A finished layer of the exact program: the states of one row line (keys) and the largest
// number of moves found for each (vals).
struct Layer {
  std::vector<LKey> keys;
  std::vector<uint8_t> vals;
  size_t size() const { return keys.size(); }
};

static int IOTHREADS = 8;       // threads reading a cache file (use 1 on a hard disk)
// Run fn(threadIndex, begin, end) over the range [0, n), cut into chunks that the threads take
// one after another (dynamic scheduling; a single thread if everything fits in one chunk).
// pos, if given, is the shared chunk cursor, which lets a monitor thread report progress.
// maxThreads > 0 limits the number of threads (used for reading files).
template <class F> static void parallelFor(size_t n, size_t chunk, F fn, std::atomic<size_t>* pos = nullptr, int maxThreads = 0) {
  std::atomic<size_t> own(0);
  std::atomic<size_t>& next = pos ? *pos : own;
  std::vector<std::thread> th;
  int nt = (n <= chunk) ? 1 : (maxThreads > 0 ? std::min(NT, maxThreads) : NT);
  for (int t = 0; t < nt; t++)
    th.emplace_back([&, t]() {
      for (;;) {
        size_t b = next.fetch_add(chunk);
        if (b >= n) break;
        fn(t, b, std::min(n, b + chunk));
      }
    });
  for (auto& x : th) x.join();
}

// Copy the occupied slots of a table into a Layer, in parallel: count the entries of every
// segment of the table, turn the counts into offsets, then copy each segment to its place.
static void extract(const Table& tb, Layer& out) {
  size_t parts = (size_t)NT * 8;
  std::vector<size_t> cnt(parts + 1, 0);
  size_t step = (tb.cap + parts - 1) / parts;
  parallelFor(parts, 1, [&](int, size_t b, size_t e) {
    for (size_t i = b; i < e; i++) {
      size_t lo = i * step, hi = std::min(tb.cap, lo + step), c = 0;
      for (size_t h = lo; h < hi; h++) c += (tb.keys[h].load(std::memory_order_relaxed) != 0);
      cnt[i + 1] = c;
    }
  });
  for (size_t i = 0; i < parts; i++) cnt[i + 1] += cnt[i];
  out.keys.resize(cnt[parts]); out.vals.resize(cnt[parts]);
  parallelFor(parts, 1, [&](int, size_t b, size_t e) {
    for (size_t i = b; i < e; i++) {
      size_t lo = i * step, hi = std::min(tb.cap, lo + step), o = cnt[i];
      for (size_t h = lo; h < hi; h++) {
        u64 k = tb.keys[h].load(std::memory_order_relaxed);
        if (k) { out.keys[o] = k - 1; out.vals[o] = tb.vals[h].load(std::memory_order_relaxed); o++; }
      }
    }
  });
}
// -DWIDE: 128-bit keys do not fit this table.  Each thread then collects the new states in a
// map of its own; solveLabeled merges the maps at the end of every row.
#ifdef WIDE
struct LKHash { size_t operator()(LKey k) const { return (size_t)mix((u64)k ^ mix((u64)(k >> 64) + 0x9e3779b97f4a7c15ULL)); } };
typedef std::unordered_map<LKey, uint8_t, LKHash> LMap;
#endif

// =========================================================================================
//  The row step of the exact program ("labeled": with the brackets)       [header, 3 and 4]
// =========================================================================================
// LW is the work record of the depth-first search over one row: the new row as far as it has
// been built, and the connections.  Strand ends are named by small ids:
//     position p of the old row line  ->  p
//     position q of the new row line  ->  P + q
//     2P and 2P+1                     ->  the two ends of a piece that starts at the square
//                                         being processed (they move on to new positions at once)
// mate[x] is the id of the other end of the piece that ends in x, or -1 if that other end is a
// true endpoint of the path (the piece is "free").
struct LW {
  int8_t mate[2 * MAXP + 2];
  uint8_t ncnt[MAXM];   // arrivals at new squares
  uint8_t ngap[MAXM];   // new gaps: 0 none, 1 L, 2 R
  int16_t last;         // "virtual" x of the last target used (square c: 3c, gap g: 3g+1 (L) / 3g+2 (R))
  // g: moves so far.  nends: true endpoints so far (set to 2 from the start for closed tours,
  // so that none can be made).  live: strand ends dangling at the moment, old ones that have
  // not been processed yet plus new ones.
  uint8_t g, nends, live;
};

// The search.  The Sink receives the results: leaf(state) when the end of the row is reached,
// complete(g) when a path or tour with g moves is completed, and stopped() lets it end the
// search early.
template <class Sink> struct LDFS {
  Sink& S;
  uint8_t otype[MAXP];      // squares: 0 EMPTY 1 FULL 2 STRAND ; gaps: 0 NONE 1 L 2 R
  uint8_t pot[MAXP + 2];    // max further emissions from positions >= p
  bool aS, aL;              // one-row / two-row moves still fit on the board
  int cut = 0;              // prune when g + pot[p] < cut
  int ne = 0; int8_t efrom[2 * MAXP], ekind[2 * MAXP];   // edges emitted on the current branch
  LDFS(Sink& s) : S(s) {}

  // Strand end a moves down to square c2 of the new row.  Returns false if the branch ends here:
  // the move would cross an earlier one, the square is full, a cycle would close too early, or
  // the path has just been completed (reported to the sink) and nothing may follow.
  inline bool arriveSq(LW& w, int a, int c2) {
    int v = 3 * c2;
    // targets must not move back to the left; equal is allowed: a square takes two arrivals
    if (v < w.last) return false;
    // the strand end that sits on the new square
    int b = P + 2 * c2;
    // first arrival: b takes over from a as the end of the piece
    if (w.ncnt[c2] == 0) {
      int m = w.mate[a]; w.mate[b] = (int8_t)m; if (m >= 0) w.mate[m] = (int8_t)b;
      w.ncnt[c2] = 1; w.last = (int16_t)v; return true;
    }
    // second arrival: the piece ending in a and the piece ending in b are joined at this square,
    // which becomes FULL.  p_ and q0 are the far ends of the two pieces.
    if (w.ncnt[c2] == 1) {
      int p_ = w.mate[a], q0 = w.mate[b];
      if (p_ == b) {                         // the two ends of one piece meet: a cycle
        if (CLOSED && w.live == 2) S.complete(*this, w.g);
        return false;
      }
      // the far ends become each other's mates (a free end passes its -1 on to the other)
      if (p_ >= 0) w.mate[p_] = (int8_t)q0;
      if (q0 >= 0) w.mate[q0] = (int8_t)p_;
      // two dangling ends are gone
      w.live -= 2; w.ncnt[c2] = 2; w.last = (int16_t)v;
      if (p_ < 0 && q0 < 0) {                // both pieces end in true endpoints: path complete
        if (w.live == 0) S.complete(*this, w.g);
        return false;
      }
      return true;
    }
    // a third arrival: the square would have three moves
    return false;
  }
  // Strand end a starts a two-row move through gap gi of the next row line, leaning left
  // (type 1) or right (type 2).  The order test is strict: a gap takes one move only.
  inline bool arriveGap(LW& w, int a, int gi, int type) {
    int v = 3 * gi + type;
    if (v <= w.last) return false;
    int b = P + 2 * gi + 1;
    int m = w.mate[a]; w.mate[b] = (int8_t)m; if (m >= 0) w.mate[m] = (int8_t)b;
    w.ngap[gi] = (uint8_t)type; w.last = (int16_t)v; return true;
  }
  // The four downward moves of square c, in increasing order of their targets:
  //     k = 0: to (r+1, c-2)                        k = 3: to (r+1, c+2)
  //     k = 1: to (r+2, c-1) through gap c-1, leaning left
  //     k = 2: to (r+2, c+1) through gap c,   leaning right
  // validK: the move stays on the board.  virtK: the virtual x of its target.  emitK: make the
  // move for strand end a.
  inline bool validK(int c, int k) const {
    switch (k) {
      case 0: return aS && c >= 2;
      case 1: return aL && c >= 1;
      case 2: return aL && c <= M - 2;
      default: return aS && c + 2 <= M - 1;
    }
  }
  static inline int virtK(int c, int k) {
    switch (k) { case 0: return 3 * c - 6; case 1: return 3 * c - 2; case 2: return 3 * c + 2; default: return 3 * c + 6; }
  }
  inline bool emitK(LW& w, int a, int c, int k) {
    switch (k) {
      case 0: return arriveSq(w, a, c - 2);
      case 1: return arriveGap(w, a, c - 1, 1);
      case 2: return arriveGap(w, a, c, 2);
      default: return arriveSq(w, a, c + 2);
    }
  }
  // remember the move (square c, move k) of the current branch, for printing an optimal path
  inline void push(int c, int k) { efrom[ne] = (int8_t)c; ekind[ne] = (int8_t)k; ne++; }

  // Process the old row line from position p on; w is the search state after the positions < p.
  void rec(int p, const LW& w) {
    if (S.stopped()) return;
    // skip the positions where nothing happens: gaps without a strand, FULL squares
    while (p < P && ((p & 1) ? otype[p] == 0 : otype[p] == 1)) p++;
    // even if every remaining square emits all it can, the count stays below what is needed
    if (w.g + pot[p] < cut) return;
    // end of the row: the new row is a state of row line r+1
    if (p == P) { S.leaf(*this, w); return; }
    if (p & 1) {                                   // transit strand: forced second half
      // it lands on square gi (leaning left) or gi+1 (leaning right)
      int gi = p >> 1, c2 = (otype[p] == 1) ? gi : gi + 1;
      // (there is always a row to land on; two-row moves are only made when they fit)
      if (!aS) return;
      LW w2 = w;
      if (arriveSq(w2, p, c2)) rec(p + 1, w2);
      return;
    }
    int c = p >> 1;
    // ids for the ends of a piece that starts at this square
    const int T1 = 2 * P, T2 = 2 * P + 1;
    // the moves that stay on the board and do not land to the left of the last target
    // (the exact test, including full squares and used gaps, is made in arriveSq / arriveGap)
    bool val[4];
    for (int k = 0; k < 4; k++) val[k] = validK(c, k) && virtK(c, k) >= w.last;
    if (otype[p] == 0) {                           // EMPTY square
      // (1) the square stays unused
      rec(p + 1, w);
      // (2) one move: the square is a true endpoint, the new piece has a free end
      if (w.nends < 2)
        for (int k = 0; k < 4; k++) if (val[k]) {  // start of the path here
          LW w2 = w; w2.mate[T1] = -1; w2.nends++; w2.live++; w2.g++;
          push(c, k);
          if (emitK(w2, T1, c, k)) rec(p + 1, w2);
          ne--;
        }
      // (3) two moves: the path passes through; a new piece with two dangling ends
      for (int k1 = 0; k1 < 4; k1++) if (val[k1])
        for (int k2 = k1 + 1; k2 < 4; k2++) if (val[k2]) {
          LW w2 = w; w2.mate[T1] = (int8_t)T2; w2.mate[T2] = (int8_t)T1; w2.live += 2; w2.g += 2;
          push(c, k1); push(c, k2);
          if (emitK(w2, T1, c, k1) && emitK(w2, T2, c, k2)) rec(p + 1, w2);
          ne -= 2;
        }
    } else {                                       // square with one strand from above
      // (1) the path ends at this square.  If the other end of its piece is a true endpoint as
      //     well, this is a complete path, valid only if nothing else is dangling.  Otherwise the
      //     other end now belongs to a piece that ends in a true endpoint.
      int m = w.mate[p];
      if (m < 0) { if (w.live == 1) S.complete(*this, w.g); }
      else if (w.nends < 2) { LW w2 = w; w2.mate[m] = -1; w2.nends++; w2.live--; rec(p + 1, w2); }
      // (2) the path goes on with one move
      for (int k = 0; k < 4; k++) if (val[k]) {
        LW w2 = w; w2.g++;
        push(c, k);
        if (emitK(w2, p, c, k)) rec(p + 1, w2);
        ne--;
      }
    }
  }

  // Decode a stored state (key, g) of row line `row`: fills otype[], the mate table and pot[],
  // and returns the work record the search starts from.
  LW load(LKey key, int g, int row) {
    // may one-row / two-row moves start from this row?
    aS = (row + 1 <= N - 1); aL = (row + 2 <= N - 1);
    LW w; memset(&w, 0, sizeof w);
    // no target used yet
    w.last = -100; w.g = (uint8_t)g;
    // st: stack of the '(' that still wait for their ')'
    int st[MAXP], sp = 0, nfree = 0, live = 0;
    for (int p = 0; p < P; p++) {
      int d, kind = -1;
      // take the digit of this position off the key: the type goes to otype[], the label to kind
      if (p & 1) { d = (int)(key % 7); key /= 7; otype[p] = d ? (uint8_t)((d - 1) / 3 + 1) : 0; if (d) kind = (d - 1) % 3; }
      else       { d = (int)(key % 5); key /= 5; otype[p] = d >= 2 ? 2 : (uint8_t)d;           if (d >= 2) kind = d - 2; }
      if (kind >= 0) {
        live++;
        // '(' waits on the stack; ')' is the mate of the last '(' on it; 'f' has no mate
        if (kind == 0) st[sp++] = p;
        else if (kind == 1) { int q = st[--sp]; w.mate[p] = (int8_t)q; w.mate[q] = (int8_t)p; }
        else { w.mate[p] = -1; nfree++; }
      }
    }
    // true endpoints so far = free strands (header, section 3)
    w.nends = (uint8_t)(CLOSED ? 2 : nfree); w.live = (uint8_t)live;
    // pot[p] = the most moves the squares at positions >= p can still emit: two for an EMPTY
    // square, one for a strand (nothing at all if no move fits on the board any more)
    pot[P] = pot[P + 1] = 0;
    for (int p = P - 1; p >= 0; p--) {
      int cap = 0;
      if (!(p & 1) && (aS || aL)) cap = (otype[p] == 0) ? 2 : (otype[p] == 2 ? 1 : 0);
      pot[p] = (uint8_t)(pot[p + 1] + cap);
    }
    ne = 0;
    return w;
  }
};

// Encode the new row at the end of a branch: fk = key of the labeled state, mk = key of its
// mirror image, rk and rmk = the same two for its pattern (labels dropped, number of endpoints
// appended; layout as in RDFS below).  The label of a strand is read off the mate table: 'f'
// if its mate is -1, '(' if the mate is further to the right, ')' otherwise.  In the mirror
// image position q goes to P-1-q, '(' and ')' change places, and so do left and right.
static inline void encodeL(const LW& w, LKey& fk, LKey& mk, u64& rk, u64& rmk) {
  fk = mk = 0; rk = rmk = 0;
  for (int q = 0; q < P; q++) {
    int dig, rd;
    if (q & 1) {
      int t = w.ngap[q >> 1];
      rd = t;
      if (t == 0) dig = 0;
      else { int m = w.mate[P + q]; int kind = m < 0 ? 2 : (m > P + q ? 0 : 1); dig = (t - 1) * 3 + 1 + kind; }
      fk += dig * W[q]; mk += MGP[dig] * W[P - 1 - q];
      rk |= (u64)rd << (2 * q); rmk |= (u64)(rd ? 3 - rd : 0) << (2 * (P - 1 - q));
    } else {
      int cnt = w.ncnt[q >> 1];
      rd = cnt;
      if (cnt == 0) dig = 0;
      else if (cnt == 2) dig = 1;
      else { int m = w.mate[P + q]; int kind = m < 0 ? 2 : (m > P + q ? 0 : 1); dig = 2 + kind; }
      fk += dig * W[q]; mk += MSQ[dig] * W[P - 1 - q];
      rk |= (u64)rd << (2 * q); rmk |= (u64)rd << (2 * (P - 1 - q));
    }
  }
  rk |= (u64)w.nends << (2 * P); rmk |= (u64)w.nends << (2 * P);
}

// =========================================================================================
//  The row step of the relaxed program, plain version (-slow, -cmp)          [header, 6 and 7]
// =========================================================================================
// The same search as LDFS without the connections: only in-degrees, gap strands and the number
// of endpoints are kept.  A strand square may end the path whenever an endpoint is left, an
// EMPTY square may start one, and cycles are not noticed.
//
// Key of a pattern: 2 bits per position, position q at bit 2q (square: in-degree 0..2; gap:
// 0 nothing, 1 left, 2 right), then the number of endpoints at bit 2P.
struct RW {
  uint8_t ncnt[MAXM];
  uint8_t ngap[MAXM];
  int16_t last;
  uint8_t g, nends;
};

template <class Sink> struct RDFS {
  Sink& S;
  uint8_t otype[MAXP];   // squares: in-degree 0/1/2 ; gaps: 0 NONE 1 L 2 R
  bool aS, aL;
  RDFS(Sink& s) : S(s) {}
  inline bool arriveSq(RW& w, int c2) {
    int v = 3 * c2;
    if (v < w.last || w.ncnt[c2] >= 2) return false;
    w.ncnt[c2]++; w.last = (int16_t)v; return true;
  }
  inline bool arriveGap(RW& w, int gi, int type) {
    int v = 3 * gi + type;
    if (v <= w.last) return false;
    w.ngap[gi] = (uint8_t)type; w.last = (int16_t)v; return true;
  }
  inline bool validK(int c, int k) const {
    switch (k) {
      case 0: return aS && c >= 2;
      case 1: return aL && c >= 1;
      case 2: return aL && c <= M - 2;
      default: return aS && c + 2 <= M - 1;
    }
  }
  static inline int virtK(int c, int k) {
    switch (k) { case 0: return 3 * c - 6; case 1: return 3 * c - 2; case 2: return 3 * c + 2; default: return 3 * c + 6; }
  }
  inline bool emitK(RW& w, int c, int k) {
    switch (k) {
      case 0: return arriveSq(w, c - 2);
      case 1: return arriveGap(w, c - 1, 1);
      case 2: return arriveGap(w, c, 2);
      default: return arriveSq(w, c + 2);
    }
  }
  // as LDFS::rec; the inert positions are the gaps without a strand and the squares of in-degree 2
  void rec(int p, const RW& w) {
    while (p < P && ((p & 1) ? otype[p] == 0 : otype[p] == 2)) p++;
    if (p == P) { S.leaf(w); return; }
    if (p & 1) {
      int gi = p >> 1, c2 = (otype[p] == 1) ? gi : gi + 1;
      if (!aS) return;
      RW w2 = w;
      if (arriveSq(w2, c2)) rec(p + 1, w2);
      return;
    }
    int c = p >> 1;
    bool val[4];
    for (int k = 0; k < 4; k++) val[k] = validK(c, k) && virtK(c, k) >= w.last;
    // EMPTY square: unused / one move (an endpoint) / two moves
    if (otype[p] == 0) {
      rec(p + 1, w);
      if (w.nends < 2)
        for (int k = 0; k < 4; k++) if (val[k]) {
          RW w2 = w; w2.nends++; w2.g++;
          if (emitK(w2, c, k)) rec(p + 1, w2);
        }
      for (int k1 = 0; k1 < 4; k1++) if (val[k1])
        for (int k2 = k1 + 1; k2 < 4; k2++) if (val[k2]) {
          RW w2 = w; w2.g += 2;
          if (emitK(w2, c, k1) && emitK(w2, c, k2)) rec(p + 1, w2);
        }
    } else {
      // in-degree 1: the path ends here (an endpoint) / goes on with one move
      if (w.nends < 2) { RW w2 = w; w2.nends++; rec(p + 1, w2); }
      for (int k = 0; k < 4; k++) if (val[k]) {
        RW w2 = w; w2.g++;
        if (emitK(w2, c, k)) rec(p + 1, w2);
      }
    }
  }
  RW load(u64 key, int g, int row) {
    aS = (row + 1 <= N - 1); aL = (row + 2 <= N - 1);
    RW w; memset(&w, 0, sizeof w);
    w.last = -100; w.g = (uint8_t)g;
    for (int p = 0; p < P; p++) otype[p] = (uint8_t)((key >> (2 * p)) & 3);
    w.nends = (uint8_t)((key >> (2 * P)) & 3);
    return w;
  }
};

// key of the new row at the end of a branch (with SYM: the smaller of the pattern and its
// mirror image)
static inline u64 encodeR(const RW& w) {
  u64 rk = 0, rmk = 0;
  for (int q = 0; q < P; q++) {
    int rd = (q & 1) ? w.ngap[q >> 1] : w.ncnt[q >> 1];
    rk |= (u64)rd << (2 * q);
    rmk |= (u64)((q & 1) ? (rd ? 3 - rd : 0) : rd) << (2 * (P - 1 - q));
  }
  rk |= (u64)w.nends << (2 * P); rmk |= (u64)w.nends << (2 * P);
  return SYM ? std::min(rk, rmk) : rk;
}

// =========================================================================================
//  Sinks: what happens with the results of a row step
// =========================================================================================
// Guard is the protocol against over-full tables, used with every shared table.  Each worker
// counts the keys it has inserted and reports them in batches of FLUSH.  When the total passes
// the limit, `over` is set; the workers stop inserting, and the caller throws the table away
// and repeats the whole row with a bigger one.
struct Guard {
  std::atomic<u64> total{0};
  std::atomic<bool> over{false};
  u64 limit = 0;
  inline void add(u64 n) { if (total.fetch_add(n, std::memory_order_relaxed) + n > limit) over.store(true, std::memory_order_relaxed); }
  inline bool isOver() const { return over.load(std::memory_order_relaxed); }
};
// a worker reports its inserts to the Guard in batches of this size
static const u64 FLUSH = 256;
// seconds between the progress lines of a long row (-progress)
static double PROGRESS_SECS = 300;
// A thread may hold up to FLUSH + one batch of inserts that it has not reported
// yet.  The limit must leave room for those from every thread, or a small table
// could fill up completely (and then an insert would search for a free slot for
// ever) before anybody notices.  Tables are never made smaller than minCap().
static inline size_t minCap() { return std::max<size_t>((size_t)1 << 16, (size_t)NT * (FLUSH + 64) * 8); }
static inline u64 guardLimit(size_t cap, double frac) {
  u64 slack = (u64)NT * (FLUSH + 64) + 64;
  return std::min((u64)(cap * frac), cap > slack ? (u64)cap - slack : 0);
}

// forward pass of the plain relaxed program: insert the new pattern with its count
struct RFwdSink {
  Table* next; Guard* guard; u64 pend = 0;
  inline void leaf(const RW& w) {
    if (guard->isOver()) return;
    pend += next->insertMax(encodeR(w), w.g);
    if (pend >= FLUSH) { guard->add(pend); pend = 0; }
  }
  void flush() { guard->add(pend); pend = 0; }
};
// backward pass: the best of (moves chosen in this row + H of the successor) over all branches
struct RBwdSink {
  const Table* hnext; int best = -1;
  inline void leaf(const RW& w) {
    int h = hnext->lookup(encodeR(w));
    if (h >= 0 && h + w.g > best) best = h + w.g;
  }
};
// The exact program.  Completed paths raise `best`.  A new state is looked up in the bound
// table of its row line: if its pattern is not there, no relaxed solution with >= T moves goes
// through it; otherwise h is the most that can still be added, and the state is dropped if
// g + h < T.  What is left goes into the table of the next layer.
struct LFwdSink {
#ifdef WIDE
  LMap* next = nullptr;
#else
  Table* next = nullptr;
#endif
  const Table* bound = nullptr; Guard* guard = nullptr; int T = 0; bool lastRow = false;
  u64 pend = 0, leaves = 0, kept = 0; int best = -1;
  void flush() { guard->add(pend); pend = 0; }
  static inline bool stopped() { return false; }
  template <class D> inline void complete(D&, int g) { if (g > best) best = g; }
  template <class D> inline void leaf(D&, const LW& w) {
    if (lastRow || guard->isOver()) return;
    leaves++;
    LKey fk, mk; u64 rk, rmk;
    encodeL(w, fk, mk, rk, rmk);
    if (bound) {
      int h = bound->lookup(SYM ? std::min(rk, rmk) : rk);
      if (h < 0 || (int)w.g + h < T) return;
    }
    kept++;
#ifdef WIDE
    auto ins = next->emplace(SYM ? std::min(fk, mk) : fk, w.g);
    if (!ins.second && ins.first->second < w.g) ins.first->second = w.g;
#else
    pend += next->insertMax(SYM ? std::min(fk, mk) : fk, w.g);
    if (pend >= FLUSH) { guard->add(pend); pend = 0; }
#endif
  }
};

// Sinks for printing an optimal path (see witness below).  EdgeRec: the moves of one row.
// FindCompleteSink stops at the first branch that completes a path with exactly `target`
// moves.  FindLeafSink stops at the first branch that produces the state targetKey with
// exactly targetVal moves; `actual` is the key of that state as it really came out (the stored
// key may be its mirror image).
struct EdgeRec { int ne = 0; int8_t ef[2 * MAXP], ek[2 * MAXP]; };
struct FindCompleteSink {
  int target = 0; bool found = false; EdgeRec er;
  inline bool stopped() const { return found; }
  template <class D> inline void complete(D& d, int g) {
    if (found || g != target) return;
    found = true; er.ne = d.ne; memcpy(er.ef, d.efrom, d.ne); memcpy(er.ek, d.ekind, d.ne);
  }
  template <class D> inline void leaf(D&, const LW&) {}
};
struct FindLeafSink {
  LKey targetKey = 0; int targetVal = 0; bool found = false; LKey actual = 0; EdgeRec er;
  inline bool stopped() const { return found; }
  template <class D> inline void complete(D&, int) {}
  template <class D> inline void leaf(D& d, const LW& w) {
    if (found || w.g != targetVal) return;
    LKey fk, mk; u64 rk, rmk; encodeL(w, fk, mk, rk, rmk);
    if ((SYM ? std::min(fk, mk) : fk) != targetKey) return;
    found = true; actual = fk; er.ne = d.ne; memcpy(er.ef, d.efrom, d.ne); memcpy(er.ek, d.ekind, d.ne);
  }
};

// the smallest power of two that is >= x
static size_t pow2ceil(size_t x) { size_t c = 1; while (c < x) c <<= 1; return c; }

// =========================================================================================
//  The relaxed program, plain version: all layers, G forwards, H backwards   [header, 7]
// =========================================================================================
struct Relaxed {
  std::vector<Layer> lay;                 // rows 0..N: patterns and G = max moves so far
  std::vector<std::vector<int8_t>> H;     // max further moves
  int opt = -1;                           // relaxed optimum = upper bound on the answer
};

// G: every pattern of every row line with the most moves above it.  Each layer is expanded
// into a hash table for the next row line (built again, twice as big, if it overflows).
static void relaxedForward(Relaxed& R) {
  double t0 = now();
  R.lay.assign(N + 1, Layer());
  // row line 0: the empty row, no endpoint used (closed tours: both "used")
  R.lay[0].keys.push_back((u64)(CLOSED ? 2 : 0) << (2 * P));
  R.lay[0].vals.push_back(0);
  for (int r = 0; r < N; r++) {
    size_t cap = pow2ceil(std::max<size_t>(minCap(), R.lay[r].size() * 4));
    for (;;) {
      Table tb; tb.alloc(cap);
      Guard guard; guard.limit = guardLimit(cap, 0.7);
      parallelFor(R.lay[r].size(), 64, [&](int, size_t b, size_t e) {
        RFwdSink s; s.next = &tb; s.guard = &guard; RDFS<RFwdSink> d(s);
        for (size_t i = b; i < e && !guard.isOver(); i++) { RW w = d.load(R.lay[r].keys[i], R.lay[r].vals[i], r); d.rec(0, w); }
        s.flush();
      });
      if (guard.isOver()) { tb.release(); cap *= 2; continue; }
      extract(tb, R.lay[r + 1]); tb.release(); break;
    }
    if (VERBOSE) fprintf(stderr, "  relaxed fwd row %2d -> %2d: %12zu patterns  (%.1fs)\n", r, r + 1, R.lay[r + 1].size(), now() - t0);
  }
}

// H by backward induction, and the filter for the target: per row line, only the patterns
// with a defined H and G + H >= Tfilter are kept.
static void relaxedBackward(Relaxed& R, int Tfilter) {
  double t0 = now();
  R.H.assign(N + 1, std::vector<int8_t>());
  // After the last row only one pattern is a finished solution: nothing dangling and both
  // endpoints used.  Its G is the optimum of the relaxed problem.
  u64 endKey = (u64)2 << (2 * P);
  // nxt: pattern -> H for the row line below the current one
  Table nxt; nxt.alloc(16);
  {
    Layer keepL; R.opt = -1;
    for (size_t i = 0; i < R.lay[N].size(); i++)
      if (R.lay[N].keys[i] == endKey) { keepL.keys.push_back(endKey); keepL.vals.push_back(R.lay[N].vals[i]); R.opt = R.lay[N].vals[i]; }
    R.lay[N] = keepL; R.H[N].assign(keepL.size(), 0);
    if (keepL.size()) nxt.insertMax(endKey, 0);
  }
  for (int r = N - 1; r >= 0; r--) {
    size_t n = R.lay[r].size();
    // expand every pattern once more; the sink looks each successor up in nxt
    std::vector<int8_t> H(n, -1);
    parallelFor(n, 64, [&](int, size_t b, size_t e) {
      RBwdSink s; s.hnext = &nxt; RDFS<RBwdSink> d(s);
      for (size_t i = b; i < e; i++) { s.best = -1; RW w = d.load(R.lay[r].keys[i], 0, r); d.rec(0, w); H[i] = toI8(s.best); }
    });
    // keep the patterns that can still reach the target; they become the lookup table for the
    // row line above
    Layer keepL; std::vector<int8_t> keepH;
    for (size_t i = 0; i < n; i++)
      if (H[i] >= 0 && (int)R.lay[r].vals[i] + H[i] >= Tfilter) { keepL.keys.push_back(R.lay[r].keys[i]); keepL.vals.push_back(R.lay[r].vals[i]); keepH.push_back(H[i]); }
    nxt.release(); nxt.alloc(pow2ceil(std::max<size_t>(16, keepL.size() * 2)));
    parallelFor(keepL.size(), 4096, [&](int, size_t b, size_t e) { for (size_t i = b; i < e; i++) nxt.insertMax(keepL.keys[i], (uint8_t)keepH[i]); });
    if (VERBOSE) fprintf(stderr, "  relaxed bwd row %2d: %12zu of %12zu patterns kept  (%.1fs)\n", r, keepL.size(), n, now() - t0);
    R.lay[r] = std::move(keepL); R.H[r] = std::move(keepH);
  }
  nxt.release();
}

// The bound tables for target T from the plain program: per row line the patterns with
// G + H >= T, with their H.  hmax[r] is the largest H of row line r (used for the cut inside
// a row of the exact program).
static void buildBounds(const Relaxed& R, int T, std::vector<Table>& bound, std::vector<int>& hmax) {
  for (auto& b : bound) b.release();
  bound.assign(N + 1, Table()); hmax.assign(N + 1, -1);
  for (int r = 0; r <= N; r++) {
    const Layer& L = R.lay[r]; const std::vector<int8_t>& H = R.H[r];
    size_t keep = 0; int hm = -1;
    for (size_t i = 0; i < L.size(); i++) if ((int)L.vals[i] + H[i] >= T) { keep++; hm = std::max(hm, (int)H[i]); }
    bound[r].alloc(pow2ceil(std::max<size_t>(16, keep * 2)));
    for (size_t i = 0; i < L.size(); i++) if ((int)L.vals[i] + H[i] >= T) bound[r].insertMax(L.keys[i], (uint8_t)H[i]);
    hmax[r] = hm;
  }
}

// =========================================================================================
//  The relaxed program, fast version: meet in the middle                     [header, 8]
// =========================================================================================
// Flipping the board upside down turns "what can still be added below row r"
// into "what a top part of depth N-1-r can contain".  Hence
//   H_r(p) = max { G_{N-1-r}(q) - transit(p) : q compatible with p },
// where q is compatible with p iff the gap strands agree (L <-> R swapped), the
// in-degrees add up to at most 2 on every square of the row, and the number of
// endpoints is right.  So only the top half of the board needs the full
// (unpruned) forward pass; deeper layers are generated with branch and bound
// against the shallow ones, and the H values come from joining mirror depths.

// In a pattern key the fields are 2 bits wide: square c at bit 4c, gap g at bit 4g+2.
static inline u64 mirrorR(u64 k) {             // mirror a relaxed key (without the endpoint field)
  u64 m = 0;
  for (int q = 0; q < P; q++) {
    u64 v = (k >> (2 * q)) & 3;
    if ((q & 1) && v) v = 3 - v;
    m |= v << (2 * (P - 1 - q));
  }
  return m;
}
static inline u64 swapGaps(u64 k) {            // L <-> R in every gap field
  for (int g = 0; g < M - 1; g++) { u64 v = (k >> (4 * g + 2)) & 3; if (v) k ^= (u64)3 << (4 * g + 2); }
  return k;
}
static inline uint32_t gapCode(u64 k) {        // compact code of the gap fields
  uint32_t c = 0;
  for (int g = 0; g < M - 1; g++) c |= (uint32_t)((k >> (4 * g + 2)) & 3) << (2 * g);
  return c;
}
// SQMASK: all square fields.  GAPMASK: all gap fields.  LOWSQ: the low bit of every square
// field (LOWSQ << 2: the low bit of every gap field).  PATMASK: the whole pattern without the
// endpoint field.  Set in fastTopHalf.
static u64 SQMASK, GAPMASK, LOWSQ, PATMASK;

// Hash table of the relaxed program: one 64-bit word per slot, (key + 1) << 8 | G, so that key
// and value are read and changed together by a single compare-and-swap.  Linear probing and
// the insert-or-raise rule are as in Table.  insertAt gets the home slot from the caller, who
// has computed and prefetched it beforehand.
struct RTab {                                  // one word per slot: (key+1) << 8 | value
  size_t cap = 0; std::atomic<u64>* s = nullptr;
  inline size_t slot(u64 key) const { return (size_t)(((unsigned __int128)mix(key) * cap) >> 64); }
  void alloc(size_t c) {
    cap = c;
    s = (std::atomic<u64>*)bigAlloc(cap * 8);
  }
  void release() { if (s) munmap((void*)s, cap * 8); s = nullptr; cap = 0; }
  inline int insertAt(size_t h, u64 key, unsigned v) {
    u64 k1 = (key + 1) << 8;
    for (;;) {
      u64 cur = s[h].load(std::memory_order_relaxed);
      if (cur == 0) { if (s[h].compare_exchange_strong(cur, k1 | v, std::memory_order_relaxed)) return 1; }
      if ((cur >> 8) == key + 1) {
        while ((cur & 255) < v) { if (s[h].compare_exchange_weak(cur, k1 | v, std::memory_order_relaxed)) break; }
        return 0;
      }
      if (++h == cap) h = 0;
    }
  }
};
// A layer of packed patterns (key << 8 | G), held in an mmap'ed buffer.
struct Buf {
  u64* p = nullptr; size_t n = 0, bytes = 0;
  size_t size() const { return n; }
  bool empty() const { return n == 0; }
  u64 operator[](size_t i) const { return p[i]; }
  void release() { if (p && bytes) munmap((void*)p, bytes); p = nullptr; n = bytes = 0; }
  static Buf make(size_t n) {
    Buf b; b.n = n; b.bytes = std::max<size_t>(n, 1) * 8;
    b.p = (u64*)bigAlloc(b.bytes);
    return b;
  }
};
// Turn a finished table into a layer without copying it elsewhere: slide the
// occupied slots to the front and give the rest of the memory back.
// (k - 256 turns the slot word (key + 1) << 8 | G into the packed entry key << 8 | G.)
static Buf compactR(RTab& tb) {
  u64* a = (u64*)(void*)tb.s; size_t o = 0;
  for (size_t h = 0; h < tb.cap; h++) { u64 k = a[h]; if (k) a[o++] = k - 256; }
  // (only whole pages can be given back; 64 KiB is a multiple of every page size in use)
  const size_t PG = 16384 * 4;
  size_t total = tb.cap * 8, keep = std::min(total, (std::max<size_t>(o, 1) * 8 + PG - 1) / PG * PG);
  if (keep < total) munmap((char*)a + keep, total - keep);
  Buf b; b.p = a; b.n = o; b.bytes = keep;
  tb.s = nullptr; tb.cap = 0;
  return b;
}

// =========================================================================================
//  The row step of the relaxed program, fast version
// =========================================================================================
// Like RDFS, but the key of the new row (rk), the key of its mirror image (rmk) and the code
// of its gaps (gcode) are built up move by move, and two things can be switched on:
//     T > 0     branch and bound against the projection tables PM of the mirror layer (used
//               for the deep rows);
//     lim >= 0  stop at position lim instead of at the end of the row (the left part of the
//               split step).
struct RW2 { u64 rk, rmk; uint32_t gcode; int16_t last; uint8_t g, nends; };

template <class Sink> struct RDFS2 {
  Sink& S;
  uint8_t otype[MAXP]; uint8_t pot[MAXP + 2];
  bool aS, aL;
  int T = 0;                                   // > 0: branch and bound
  const std::vector<int8_t>* PM = nullptr;     // PM[j][code of gaps 0..j-1][slice]
  int lim = -1;                                // stop at this position instead of the end of the row (split step)
  RDFS2(Sink& s) : S(s) {}
  // one more arrival at square c2: add 1 to its field (and to the field of square M-1-c2 in the
  // mirror image); refused if it would cross an earlier move or the square already has two
  inline bool arriveSq(RW2& w, int c2) {
    int v = 3 * c2;
    if (v < w.last || ((w.rk >> (4 * c2)) & 3) >= 2) return false;
    w.rk += (u64)1 << (4 * c2); w.rmk += (u64)1 << (4 * (M - 1 - c2)); w.last = (int16_t)v; return true;
  }
  // a two-row move through gap gi; in the mirror image it is gap M-2-gi leaning the other way
  inline bool arriveGap(RW2& w, int gi, int type) {
    int v = 3 * gi + type;
    if (v <= w.last) return false;
    w.rk |= (u64)type << (4 * gi + 2); w.rmk |= (u64)(3 - type) << (4 * (M - 2 - gi) + 2);
    w.gcode |= (uint32_t)type << (2 * gi); w.last = (int16_t)v; return true;
  }
  inline bool validK(int c, int k) const {
    switch (k) {
      case 0: return aS && c >= 2;
      case 1: return aL && c >= 1;
      case 2: return aL && c <= M - 2;
      default: return aS && c + 2 <= M - 1;
    }
  }
  static inline int virtK(int c, int k) {
    switch (k) { case 0: return 3 * c - 6; case 1: return 3 * c - 2; case 2: return 3 * c + 2; default: return 3 * c + 6; }
  }
  inline bool emitK(RW2& w, int c, int k) {
    switch (k) {
      case 0: return arriveSq(w, c - 2);
      case 1: return arriveGap(w, c - 1, 1);
      case 2: return arriveGap(w, c, 2);
      default: return arriveSq(w, c + 2);
    }
  }
  // as LDFS::rec, for patterns
  void rec(int p, const RW2& w) {
    const int end = lim < 0 ? P : lim;
    while (p < end && ((p & 1) ? otype[p] == 0 : otype[p] == 2)) p++;
    // Branch and bound.  The new gaps 0..j-1 can no longer change (the squares still to come can
    // only reach gaps further right).  ub = the best G - transit of a pattern of the mirror layer
    // that agrees with these gaps and leaves room for the endpoints already used: an upper bound
    // on H of whatever new row this branch ends in.  pot[p] = the most moves the rest of the old
    // row can still emit.  If even the sum stays below T, no useful pattern can come out.
    if (T) {
      int j = (p == P) ? M - 1 : std::max(0, ((p + 1) >> 1) - 1);      // gaps 0..j-1 are final
      int ub = PM[j][(size_t)(w.gcode & (((uint32_t)1 << (2 * j)) - 1)) * 3 + (CLOSED ? 2 : 2 - w.nends)];
      if ((int)w.g + pot[p] + ub < T) return;
    }
    // end of the row (or of the left part): hand the new row, complete or partial, to the sink
    if (p == end) { S.leaf(w); return; }
    if (p & 1) {
      int gi = p >> 1, c2 = (otype[p] == 1) ? gi : gi + 1;
      if (!aS) return;
      RW2 w2 = w;
      if (arriveSq(w2, c2)) rec(p + 1, w2);
      return;
    }
    int c = p >> 1;
    bool val[4];
    for (int k = 0; k < 4; k++) val[k] = validK(c, k) && virtK(c, k) >= w.last;
    if (otype[p] == 0) {
      rec(p + 1, w);
      if (w.nends < 2)
        for (int k = 0; k < 4; k++) if (val[k]) {
          RW2 w2 = w; w2.nends++; w2.g++;
          if (emitK(w2, c, k)) rec(p + 1, w2);
        }
      for (int k1 = 0; k1 < 4; k1++) if (val[k1])
        for (int k2 = k1 + 1; k2 < 4; k2++) if (val[k2]) {
          RW2 w2 = w; w2.g += 2;
          if (emitK(w2, c, k1) && emitK(w2, c, k2)) rec(p + 1, w2);
        }
    } else {
      if (w.nends < 2) { RW2 w2 = w; w2.nends++; rec(p + 1, w2); }
      for (int k = 0; k < 4; k++) if (val[k]) {
        RW2 w2 = w; w2.g++;
        if (emitK(w2, c, k)) rec(p + 1, w2);
      }
    }
  }
  // decode a packed layer entry (key << 8 | G); pot[] as in LDFS::load, with in-degrees
  RW2 load(u64 packed, int row) {
    aS = (row + 1 <= N - 1); aL = (row + 2 <= N - 1);
    u64 key = packed >> 8;
    RW2 w; w.rk = w.rmk = 0; w.gcode = 0; w.last = -100; w.g = (uint8_t)(packed & 255);
    for (int p = 0; p < P; p++) otype[p] = (uint8_t)((key >> (2 * p)) & 3);
    w.nends = (uint8_t)((key >> (2 * P)) & 3);
    pot[P] = pot[P + 1] = 0;
    for (int p = P - 1; p >= 0; p--) {
      int cap = 0;
      if (!(p & 1) && (aS || aL)) cap = 2 - otype[p];
      pot[p] = (uint8_t)(pot[p + 1] + cap);
    }
    return w;
  }
};

// -part i/n (only with -step): keep only the new patterns whose key hashes to part i of n.
// The parts are disjoint and together are the whole layer, so their counts add up to its
// count and their checksums (sums mod 2^64) to its checksum.  The part is decided by another
// hash than the slot (a constant is mixed in first), so a part fills its table evenly.
static int NPART = 1, PART = 0;
static const u64 PARTSALT = 0x2545f4914f6cdd1dULL;

// Sink of the fast step.  A new row is hashed and its slot prefetched at once, but inserted
// only when a batch of 32 has come together, so that the cache misses of a batch overlap
// instead of being taken one after the other.
struct RFwdSink2 {                             // batched inserts with prefetch
  RTab* next; Guard* guard; u64 pend = 0, leaves = 0;
  static const int B = 32; int nb = 0; u64 bk[B]; size_t bh[B]; uint8_t bv[B];
  inline void leaf(const RW2& w) {
    // the key that is stored: with SYM the smaller of the pattern and its mirror image; the
    // endpoint field is appended
    u64 key = (SYM ? std::min(w.rk, w.rmk) : w.rk) | ((u64)w.nends << (2 * P));
    leaves++;
    if (NPART > 1 && mix(key ^ PARTSALT) % (u64)NPART != (u64)PART) return;   // another part's
    size_t h = next->slot(key);
    __builtin_prefetch((const void*)&next->s[h], 1);
    bk[nb] = key; bh[nb] = h; bv[nb] = w.g;
    if (++nb == B) drain();
  }
  void drain() {
    if (!guard->isOver()) for (int i = 0; i < nb; i++) pend += next->insertAt(bh[i], bk[i], bv[i]);
    nb = 0;
    if (pend >= FLUSH) { guard->add(pend); pend = 0; }
  }
  void flush() { drain(); guard->add(pend); pend = 0; }
};

// =========================================================================================
//  Sorting a layer
// =========================================================================================
// Sample sort.  The keys are split into nb buckets whose boundaries are taken from a random
// sample, so that the buckets get about equally full whatever the distribution of the keys
// is.  One pass counts, a second one scatters the entries into a second buffer (every thread
// has its own write positions, so no synchronisation is needed), then every bucket is sorted
// on its own.  For a moment the layer is in memory twice.
template <class F> static void parallelRanges(size_t n, F fn) {      // NT contiguous pieces, one per thread
  int nt = n < 4096 ? 1 : NT;
  size_t per = (n + nt - 1) / nt;
  std::vector<std::thread> th;
  for (int t = 0; t < nt; t++) th.emplace_back([&, t]() { size_t lo = std::min(n, t * per), hi = std::min(n, lo + per); fn(t, lo, hi); });
  for (auto& x : th) x.join();
}
static void sortBuf(Buf& b) {
  size_t n = b.size();
  if (n < ((size_t)1 << 17) || NT == 1) { std::sort(b.p, b.p + n); return; }
  // number of buckets; 32 sample keys per bucket, every 32nd of the sorted sample is a boundary
  size_t nb = std::min<size_t>(65536, std::max<size_t>(64, n >> 13));
  const size_t over = 32;
  std::vector<u64> sample(nb * over);
  u64 x = 0x243F6A8885A308D3ULL;
  for (auto& v : sample) { x = x * 6364136223846793005ULL + 1442695040888963407ULL; v = b.p[(size_t)(((unsigned __int128)(x ^ (x >> 29)) * n) >> 64)]; }
  std::sort(sample.begin(), sample.end());
  std::vector<u64> split(nb - 1);
  for (size_t i = 0; i + 1 < nb; i++) split[i] = sample[(i + 1) * over];
  auto bucketOf = [&](u64 v) { return (size_t)(std::upper_bound(split.begin(), split.end(), v) - split.begin()); };
  // cnt[t][k]: first the number of keys of thread t's range that belong to bucket k, then the
  // place where thread t writes its next key of bucket k; start[k]: where bucket k begins
  std::vector<std::vector<size_t>> cnt(NT, std::vector<size_t>(nb, 0));
  parallelRanges(n, [&](int t, size_t lo, size_t hi) { for (size_t i = lo; i < hi; i++) cnt[t][bucketOf(b.p[i])]++; });
  std::vector<size_t> start(nb + 1, 0);
  for (size_t k = 0; k < nb; k++) {
    size_t o = start[k];
    for (int t = 0; t < NT; t++) { size_t c = cnt[t][k]; cnt[t][k] = o; o += c; }
    start[k + 1] = o;
  }
  Buf d = Buf::make(n);
  parallelRanges(n, [&](int t, size_t lo, size_t hi) { for (size_t i = lo; i < hi; i++) { u64 v = b.p[i]; d.p[cnt[t][bucketOf(v)]++] = v; } });
  parallelFor(nb, 1, [&](int, size_t lo, size_t hi) { for (size_t k = lo; k < hi; k++) std::sort(d.p + start[k], d.p + start[k + 1]); });
  b.release(); b = d;
}
// strictly increasing?  (the keys of a layer are distinct)
static bool isSorted(const Buf& b) {
  std::atomic<bool> ok(true);
  parallelFor(b.size(), (size_t)1 << 20, [&](int, size_t lo, size_t hi) {
    for (size_t i = std::max<size_t>(lo, 1); i < hi; i++) if (b.p[i - 1] >= b.p[i]) { ok = false; return; }
  });
  return ok.load();
}

// =========================================================================================
//  The split row step                                                        [header, 10]
// =========================================================================================
// The plain step expands every source pattern by a depth-first search over the
// whole row.  A source has hundreds of successors and every successor is reached
// from hundreds of sources, so nearly all of that work is redundant.  Cutting
// the row in two removes most of it: sources that share their right part
// (positions >= h; these are the high bits of the key, so in a sorted layer they
// are neighbours) are handled together.  Their left parts are expanded first;
// the partial new rows this gives -- many coincide -- are merged, keeping the
// best count for each, and only then is the common right part expanded.
// Everything the right part can do depends only on the partial new row (the
// rightmost target used so far is its rightmost non-zero entry), on the number
// of endpoints used, and on the right part itself, so merging loses nothing.
// -nosplit switches the split step off; -split h sets the cut position
static bool SPLIT = true;
static int SPLITAT = -1;
static int LOW = 0;                                // -low L: only look for solutions with >= L moves
static std::vector<int> LOWS;                      //         (one value, or one per height of the list)
// The cut: by default an even position h = 2c a little right of the middle (the merged partial
// rows are few, so it pays to do more of the work before the merge).  The left part then
// consists of the squares and gaps before square c.
static inline int splitPos() { int h = SPLITAT >= 0 ? SPLITAT : 2 * ((9 * M + 8) / 16); return std::max(0, std::min(P, h)); }
static inline int lastOf(u64 rk) {                 // virtual position of the rightmost entry of a partial new row
  if (!rk) return -100;
  // q = the highest non-empty field; a square field stands for virtual x 3c, a gap field for
  // 3g + 1 or 3g + 2 according to its type
  int q = (63 - __builtin_clzll(rk)) >> 1;
  return (q & 1) ? 3 * (q >> 1) + (int)((rk >> (2 * q)) & 3) : 3 * (q >> 1);
}

// Sink of the left part: a small hash table that belongs to one thread and one group of
// sources.  ent holds the distinct partial rows with their best count, idx is the index (open
// addressing; a slot holds the number of the entry plus 1, 0 = empty).
struct MidSink {                                   // partial new rows of one group of sources: key -> best count
  std::vector<u64> ent;                            // (partial row | endpoints << 2P) << 8 | count
  std::vector<uint32_t> idx; size_t mask = 0; u64 leaves = 0;
  MidSink() { idx.assign(1024, 0); mask = 1023; }
  inline void leaf(const RW2& w) {
    leaves++;
    u64 key = w.rk | ((u64)w.nends << (2 * P));
    // look the partial row up: known -> keep the larger count; new -> append it
    size_t h = (size_t)mix(key) & mask;
    for (;;) {
      uint32_t e = idx[h];
      if (!e) break;
      if ((ent[e - 1] >> 8) == key) { if ((ent[e - 1] & 255) < w.g) ent[e - 1] = (key << 8) | w.g; return; }
      h = (h + 1) & mask;
    }
    ent.push_back((key << 8) | w.g); idx[h] = (uint32_t)ent.size();
    if (ent.size() * 2 > idx.size()) {             // grow
      idx.assign(idx.size() * 2, 0); mask = idx.size() - 1;
      for (size_t i = 0; i < ent.size(); i++) { size_t g = (size_t)mix(ent[i] >> 8) & mask; while (idx[g]) g = (g + 1) & mask; idx[g] = (uint32_t)(i + 1); }
    }
  }
  // empty the index for the next group: wholesale if it is fairly full, else entry by entry
  void clear() {
    if (ent.size() * 16 > idx.size()) std::fill(idx.begin(), idx.end(), 0);
    else for (size_t i = 0; i < ent.size(); i++) { size_t g = (size_t)mix(ent[i] >> 8) & mask; while (idx[g] != (uint32_t)(i + 1)) g = (g + 1) & mask; idx[g] = 0; }
    ent.clear();
  }
};

// =========================================================================================
//  One step of the fast relaxed program: expand a layer into the next
// =========================================================================================
//     T == 0   every successor is produced (top half) -- by the split step if the source layer
//              is sorted, else by a search over the whole row for every source;
//     T  > 0   branch and bound for target T against the projections PM of the mirror layer
//              (deep rows).
// The new layer replaces dst (unsorted).  expect > 0 is the predicted size of the result and
// determines the size of the table; if the table gets too full, everything is done again with
// a table half as big again.  nleaves / nwork return counts for the progress report.
static void fastStep(const Buf& src, int row, Buf& dst, int T, const std::vector<int8_t>* PM, u64* nleaves, double expect = 0, bool sorted = false, u64* nwork = nullptr) {
  const bool split = !T && SPLIT && sorted && splitPos() > 0 && splitPos() < P;
  size_t cap = minCap();
  if (!T) cap = std::max(cap, (size_t)((expect > 0 ? expect : src.size() * 3.0) / 0.8));
  for (;;) {
    RTab tb; tb.alloc(cap);
    Guard guard; guard.limit = guardLimit(cap, 0.85);
    std::atomic<u64> al(0);
    std::atomic<size_t> pos(0); std::atomic<bool> done(false);
    std::thread mon;
    if (VERBOSE && !T && src.size() >= 50000000)      // long row: report progress now and then
      mon = std::thread([&]() {
        double t0 = now(), last = t0;
        while (!done.load()) {
          std::this_thread::sleep_for(std::chrono::milliseconds(250));
          if (now() - last < PROGRESS_SECS) continue;
          last = now();
          double f = std::min(1.0, (double)pos.load() / (double)src.size());
          fprintf(stderr, "      ... row %d: %5.1f%% expanded, %llu patterns so far, %.0fs (about %.0fs to go)\n", row, 100 * f,
                  (unsigned long long)guard.total.load(), last - t0, f > 0 ? (last - t0) * (1 - f) / f : 0.0);
        }
      });
    std::atomic<u64> awork(0), amid(0);
    if (split) {
      // A packed entry shifted right by sh keeps the fields of the positions >= h and the endpoint
      // field: the "right part".  Sources with the same right part are neighbours and form a group.
      const int h = splitPos(), sh = 8 + 2 * h;
      const size_t n = src.size();
      parallelFor(n, 1024, [&](int, size_t b, size_t e) {
        // dA expands left parts into `mid`, dB expands right parts into the big table
        RFwdSink2 fin; fin.next = &tb; fin.guard = &guard; RDFS2<RFwdSink2> dB(fin);
        MidSink mid; RDFS2<MidSink> dA(mid); dA.lim = h;
        u64 work = 0;
        size_t i = b;                                // a block handles the groups that start inside it
        if (i > 0) { u64 prev = src[i - 1] >> sh; while (i < e && (src[i] >> sh) == prev) i++; }
        while (i < e && !guard.isOver()) {
          u64 top = src[i] >> sh; size_t j = i;
          // the group is src[i..j): expand the left part of every member; equal partial rows merge
          for (; j < n && (src[j] >> sh) == top; j++) { RW2 w = dA.load(src[j], row); dA.rec(0, w); }
          // the right part is the same for the whole group: take it from the member loaded last
          memcpy(dB.otype, dA.otype, sizeof dB.otype); dB.aS = dA.aS; dB.aL = dA.aL;
          // for every merged partial row: restore the search state (the mirror key and the last target
          // follow from the partial row itself) and expand the right part
          for (u64 x : mid.ent) {
            u64 key = x >> 8;
            RW2 w; w.rk = key & PATMASK; w.rmk = mirrorR(w.rk); w.gcode = 0; w.last = (int16_t)lastOf(w.rk);
            w.g = (uint8_t)(x & 255); w.nends = (uint8_t)((key >> (2 * P)) & 3);
            dB.rec(h, w);
          }
          work += mid.ent.size(); mid.clear();
          i = j;
        }
        fin.flush(); al += fin.leaves; awork += work + mid.leaves; amid += work;
      }, &pos);
    } else
    // the plain step: one search over the whole row for every source
    parallelFor(src.size(), T ? 4096 : 64, [&](int, size_t b, size_t e) {
      RFwdSink2 s; s.next = &tb; s.guard = &guard; RDFS2<RFwdSink2> d(s); d.T = T; d.PM = PM;
      bool canEmit = (row + 1 <= N - 1);
      for (size_t i = b; i < e && !guard.isOver(); i++) {
        if (T) {   // root bound without decoding: G + (2M - sum of in-degrees) + best projection
          u64 key = src[i] >> 8; int en = (int)((key >> (2 * P)) & 3);
          int deg = __builtin_popcountll(key & LOWSQ) + 2 * __builtin_popcountll((key >> 1) & LOWSQ);
          if ((int)(src[i] & 255) + (canEmit ? 2 * M - deg : 0) + PM[0][CLOSED ? 2 : 2 - en] < T) continue;
        }
        RW2 w = d.load(src[i], row); d.rec(0, w);
      }
      s.flush(); al += s.leaves;
    }, &pos);
    done = true; if (mon.joinable()) mon.join();
    // table too full: forget it and start again with a bigger one; otherwise it becomes the layer
    if (guard.isOver()) { tb.release(); cap = cap + cap / 2; if (VERBOSE && cap > ((size_t)1 << 26)) fprintf(stderr, "    (table too small, retrying with %zu slots)\n", cap); continue; }
    dst.release(); dst = compactR(tb);
    if (nleaves) *nleaves = al;
    if (nwork) *nwork = awork;
    if (split && getenv("UK_STATS")) fprintf(stderr, "    [split stats row %d: %.2f left leaves/source, %.2f partial rows/source, %.2f inserts/partial row]\n", row,
        (double)(awork - amid) / src.size(), (double)amid / src.size(), (double)al / std::max<u64>(1, amid));
    break;
  }
}

// =========================================================================================
//  Projections and joins                                                     [header, 8]
// =========================================================================================
// Projection of a complete layer F.  For every pattern of F: tr = its number of gap strands,
// val = G - tr, code = its gaps as the other side sees them (left and right exchanged).  The
// entry [code][s] takes the largest val among the patterns with at most s endpoints.  A stored
// pattern also stands for its mirror image, so both are entered.  PM[M-1] is this table; PM[j]
// is its maximum over all codes that agree on the gaps 0..j-1 (the code of gap i is at bits
// 2i, 2i+1), obtained from PM[j+1] by maximising over the three values of gap j.
static void buildPM(const Buf& F, std::vector<std::vector<int8_t>>& PM) {
  size_t full = (size_t)1 << (2 * (M - 1));
  std::vector<std::atomic<int8_t>> pr(full * 3);
  parallelFor(full * 3, 1 << 16, [&](int, size_t b, size_t e) { for (size_t i = b; i < e; i++) pr[i].store(-100, std::memory_order_relaxed); });
  parallelFor(F.size(), 1 << 14, [&](int, size_t b, size_t e) {
    for (size_t i = b; i < e; i++) {
      u64 key = F[i] >> 8; int G = (int)(F[i] & 255);
      int en = (int)((key >> (2 * P)) & 3); u64 pat = key & PATMASK;
      int tr = __builtin_popcountll((pat | (pat >> 1)) & (LOWSQ << 2));
      int val = toI8(G - tr);
      u64 or2[2] = {pat, mirrorR(pat)};
      for (int o = 0; o < (SYM ? 2 : 1); o++) {
        uint32_t code = gapCode(swapGaps(or2[o]));
        for (int sl = (CLOSED ? 2 : en); sl <= 2; sl++) {
          std::atomic<int8_t>& a = pr[(size_t)code * 3 + sl];
          int8_t old = a.load(std::memory_order_relaxed);
          while (old < val && !a.compare_exchange_weak(old, (int8_t)val, std::memory_order_relaxed)) {}
        }
      }
    }
  });
  PM.assign(M, std::vector<int8_t>());
  PM[M - 1].resize(full * 3);
  parallelFor(full * 3, 1 << 16, [&](int, size_t b, size_t e) { for (size_t i = b; i < e; i++) PM[M - 1][i] = pr[i].load(std::memory_order_relaxed); });
  for (int j = M - 2; j >= 0; j--) {
    size_t n = (size_t)1 << (2 * j);
    PM[j].assign(n * 3, -100);
    for (size_t c = 0; c < n; c++)
      for (int x = 0; x < 3; x++)
        for (int sl = 0; sl < 3; sl++)
          PM[j][c * 3 + sl] = std::max(PM[j][c * 3 + sl], PM[j + 1][(c | ((size_t)x << (2 * j))) * 3 + sl]);
  }
}

// a useful pattern of a row line: G = most moves above, H = most moves that can be added below
struct Useful { u64 key; uint8_t G; int16_t H; };

// Join a complete layer F (row line m, seen from above) with a small set Q of patterns of the
// mirror line (row line N-1-m, i.e. the same line seen from below).  For every pair that fits
// (header, section 8) and has G + G' - transit >= T, the partner's G' - transit is a candidate
// for H.  Appended to outF: the patterns of F that have such a partner, with their H.  hQ[i]:
// the H of Q[i], or -1 if it has no partner.
static void joinLayers(const Buf& F, const Buf& Q, int T, std::vector<Useful>& outF, std::vector<int16_t>& hQ) {
  // Q in both orientations (a stored pattern stands for its mirror image too), prepared for the
  // comparison: gkey = its gaps as F sees them, sq = its square fields.  Sorted by gkey, with a
  // small hash index from gkey to the first entry.
  struct Ent { u64 gkey, sq; int e, G; uint32_t idx; };
  std::vector<Ent> ents;
  for (size_t i = 0; i < Q.size(); i++) {
    u64 key = Q[i] >> 8; int G = (int)(Q[i] & 255); int en = (int)((key >> (2 * P)) & 3); u64 pat = key & PATMASK;
    u64 m = mirrorR(pat);
    ents.push_back({swapGaps(pat) & GAPMASK, pat & SQMASK, en, G, (uint32_t)i});
    if (SYM && m != pat) ents.push_back({swapGaps(m) & GAPMASK, m & SQMASK, en, G, (uint32_t)i});
  }
  std::sort(ents.begin(), ents.end(), [](const Ent& a, const Ent& b) { return a.gkey < b.gkey; });
  // open-addressing index: gkey -> first entry
  size_t hc = pow2ceil(std::max<size_t>(16, ents.size() * 4)), hm = hc - 1;
  std::vector<u64> hk(hc, ~(u64)0); std::vector<uint32_t> hv(hc, 0);
  for (size_t i = 0; i < ents.size(); i++)
    if (i == 0 || ents[i].gkey != ents[i - 1].gkey) {
      size_t h = mix(ents[i].gkey) & hm;
      while (hk[h] != ~(u64)0) h = (h + 1) & hm;
      hk[h] = ents[i].gkey; hv[h] = (uint32_t)i;
    }
  std::vector<std::atomic<int16_t>> hq(Q.size());
  for (auto& a : hq) a.store(-1);
  std::vector<std::vector<Useful>> loc(NT);
  parallelFor(F.size(), 1 << 14, [&](int t, size_t b, size_t e) {
    for (size_t i = b; i < e; i++) {
      // all entries of Q with the same gaps as this pattern of F ...
      u64 key = F[i] >> 8; int G = (int)(F[i] & 255); int en = (int)((key >> (2 * P)) & 3); u64 pat = key & PATMASK;
      u64 gk = pat & GAPMASK;
      size_t h = mix(gk) & hm;
      while (hk[h] != ~(u64)0 && hk[h] != gk) h = (h + 1) & hm;
      if (hk[h] == ~(u64)0) continue;
      int tr = __builtin_popcountll((gk | (gk >> 1)) & (LOWSQ << 2));
      u64 sq = pat & SQMASK; int best = -1;
      for (size_t j = hv[h]; j < ents.size() && ents[j].gkey == gk; j++) {
        const Ent& q = ents[j];
        // ... are tested square by square.  The square fields are 4 bits apart, so the sum of the two
        // patterns holds the total degree 0..4 of every square in its own field: 3 shows as both low
        // bits set, 4 as the third bit.  `ones` counts the squares of total degree 1, the endpoints
        // that lie on this row.
        u64 sum = sq + q.sq;
        if (((sum & (sum >> 1)) | (sum >> 2)) & LOWSQ) continue;           // some square would get degree 3 or 4
        int ones = __builtin_popcountll(sum & ~(sum >> 1) & LOWSQ);
        if (CLOSED ? (ones != 0) : (en + q.e + ones != 2)) continue;
        if (G + q.G - tr < T) continue;
        // a fitting pair: H candidate for the pattern of F, and for the entry of Q
        best = std::max(best, q.G - tr);
        std::atomic<int16_t>& a = hq[q.idx]; int16_t v = (int16_t)(G - tr), old = a.load(std::memory_order_relaxed);
        while (old < v && !a.compare_exchange_weak(old, v, std::memory_order_relaxed)) {}
      }
      if (best >= 0) loc[t].push_back({key, (uint8_t)G, (int16_t)best});
    }
  });
  for (auto& v : loc) outF.insert(outF.end(), v.begin(), v.end());
  hQ.resize(Q.size());
  for (size_t i = 0; i < Q.size(); i++) hQ[i] = hq[i].load();
}

// =========================================================================================
//  Layers on disk (-cache DIR)
// =========================================================================================
// File of a layer: a 64-byte header (magic, width, open / closed, symmetry, depth, number of
// entries, checksum), then the packed entries, 8 bytes each.  The file name contains width,
// kind, symmetry and depth.  A file is used only if the header fits, the size is right and the
// checksum of the data agrees.
// the directory given with -cache (empty: no cache)
static std::string CACHE;
struct LayerHdr { char magic[8]; u64 m, closed, sym, depth, n, check, pad; };   // 64 bytes
static u64 layerCheck(const Buf& b) {              // order-independent checksum
  std::atomic<u64> acc(0);
  parallelFor(b.size(), (size_t)1 << 20, [&](int, size_t lo, size_t hi) {
    u64 s = 0; for (size_t i = lo; i < hi; i++) s += mix(b.p[i] ^ 0x9e3779b97f4a7c15ULL);
    acc.fetch_add(s, std::memory_order_relaxed);
  });
  return acc.load();
}
static std::string layerPath(int depth) {
  char buf[64]; snprintf(buf, sizeof buf, "/top_w%d_%s_%s_F%d.bin", M, CLOSED ? "closed" : "open", SYM ? "sym" : "nosym", depth);
  return CACHE + buf;
}
// read layer `depth` from the cache (in pieces of 64 MB, by up to IOTHREADS threads); false if
// there is no usable file
static bool loadLayer(int depth, Buf& out) {
  if (CACHE.empty()) return false;
  std::string path = layerPath(depth);
  int fd = open(path.c_str(), O_RDONLY);
  if (fd < 0) return false;
  LayerHdr h; struct stat st;
  bool ok = pread(fd, &h, sizeof h, 0) == (ssize_t)sizeof h && !memcmp(h.magic, "UKLAYER1", 8) && h.m == (u64)M && h.closed == (u64)CLOSED &&
            h.sym == (u64)SYM && h.depth == (u64)depth && fstat(fd, &st) == 0 && (u64)st.st_size == sizeof h + h.n * 8;
  if (!ok) { close(fd); fprintf(stderr, "  cache file %s does not fit, ignoring it\n", path.c_str()); return false; }
  Buf b = Buf::make(h.n);
  const size_t CH = (size_t)1 << 26; size_t total = (size_t)h.n * 8;
  std::atomic<bool> bad(false);
  parallelFor((total + CH - 1) / CH, 1, [&](int, size_t lo, size_t hi) {
    for (size_t c = lo; c < hi; c++) {
      size_t off = c * CH, len = std::min(CH, total - off);
      while (len > 0) {
        ssize_t got = pread(fd, (char*)b.p + off, len, (off_t)(sizeof h + off));
        if (got <= 0) { bad = true; return; }
        off += (size_t)got; len -= (size_t)got;
      }
    }
  }, nullptr, IOTHREADS);
  close(fd);
  if (bad.load() || layerCheck(b) != h.check) { b.release(); fprintf(stderr, "  cache file %s is damaged, ignoring it\n", path.c_str()); return false; }
  out.release(); out = b;
  return true;
}
// Write layer `depth` to the cache.  It is written under a temporary name and renamed when it
// is complete, so that an interrupted run never leaves a file that looks finished.  Nothing is
// written if less than 60 GB would be left on the disk.
static bool saveLayer(int depth, const Buf& b) {
  if (CACHE.empty()) return false;
  double t0 = now();
  std::string path = layerPath(depth), tmp = path + ".tmp";
  size_t total = b.size() * 8;
  struct statvfs vf;
  if (statvfs(CACHE.c_str(), &vf) != 0 || (double)vf.f_bavail * (double)vf.f_frsize < (double)total + 60e9) {
    fprintf(stderr, "  not caching layer %d: directory missing, or less than 60 GB would be left on that disk\n", depth); return false;
  }
  int fd = open(tmp.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644);
  if (fd < 0) { fprintf(stderr, "  cannot write %s\n", tmp.c_str()); return false; }
  LayerHdr h; memset(&h, 0, sizeof h); memcpy(h.magic, "UKLAYER1", 8);
  h.m = (u64)M; h.closed = (u64)CLOSED; h.sym = (u64)SYM; h.depth = (u64)depth; h.n = b.size(); h.check = layerCheck(b);
  bool ok = pwrite(fd, &h, sizeof h, 0) == (ssize_t)sizeof h;
  const size_t CH = (size_t)1 << 26;
  for (size_t off = 0; ok && off < total;) {
    ssize_t put = pwrite(fd, (const char*)b.p + off, std::min(CH, total - off), (off_t)(sizeof h + off));
    if (put <= 0) ok = false; else off += (size_t)put;
  }
  ok = (fsync(fd) == 0) && ok;
  ok = (close(fd) == 0) && ok;
  if (ok && rename(tmp.c_str(), path.c_str()) == 0) { if (VERBOSE) fprintf(stderr, "      layer %d saved to %s  (%.1f GB, %.0fs)\n", depth, path.c_str(), total / 1e9, now() - t0); return true; }
  unlink(tmp.c_str()); fprintf(stderr, "  writing %s failed\n", path.c_str());
  return false;
}
static bool layerOnDisk(int depth, size_t* n) {    // a complete file for this layer exists (header check only)
  if (CACHE.empty()) return false;
  int fd = open(layerPath(depth).c_str(), O_RDONLY);
  if (fd < 0) return false;
  LayerHdr h; struct stat st;
  bool ok = pread(fd, &h, sizeof h, 0) == (ssize_t)sizeof h && !memcmp(h.magic, "UKLAYER1", 8) && h.m == (u64)M && h.closed == (u64)CLOSED &&
            h.sym == (u64)SYM && h.depth == (u64)depth && fstat(fd, &st) == 0 && (u64)st.st_size == sizeof h + h.n * 8;
  close(fd);
  if (ok && n) *n = (size_t)h.n;
  return ok;
}
// the projection tables of a layer can be kept as well (used by -lowmem, where
// rebuilding them would mean reading the whole layer back)
static std::string pmPath(int depth) {
  char buf[64]; snprintf(buf, sizeof buf, "/top_w%d_%s_%s_PM%d.bin", M, CLOSED ? "closed" : "open", SYM ? "sym" : "nosym", depth);
  return CACHE + buf;
}
static u64 pmCheck(const std::vector<std::vector<int8_t>>& PM) {
  u64 h = 1469598103934665603ULL;
  for (auto& v : PM) for (int8_t b : v) h = (h ^ (uint8_t)b) * 1099511628211ULL;
  return h;
}
static bool loadPM(int depth, std::vector<std::vector<int8_t>>& PM) {
  if (CACHE.empty()) return false;
  FILE* f = fopen(pmPath(depth).c_str(), "rb");
  if (!f) return false;
  LayerHdr h; u64 total = 0;
  std::vector<std::vector<int8_t>> t(M);
  for (int j = 0; j < M; j++) { t[j].resize(((size_t)1 << (2 * j)) * 3); total += t[j].size(); }
  bool ok = fread(&h, sizeof h, 1, f) == 1 && !memcmp(h.magic, "UKPMTAB1", 8) && h.m == (u64)M && h.closed == (u64)CLOSED && h.sym == (u64)SYM &&
            h.depth == (u64)depth && h.n == total;
  for (int j = 0; ok && j < M; j++) ok = fread(t[j].data(), 1, t[j].size(), f) == t[j].size();
  fclose(f);
  if (!ok || pmCheck(t) != h.check) { fprintf(stderr, "  cache file %s does not fit or is damaged, ignoring it\n", pmPath(depth).c_str()); return false; }
  PM.swap(t);
  return true;
}
static void savePM(int depth, const std::vector<std::vector<int8_t>>& PM) {
  if (CACHE.empty()) return;
  std::string path = pmPath(depth), tmp = path + ".tmp";
  FILE* f = fopen(tmp.c_str(), "wb");
  if (!f) return;
  LayerHdr h; memset(&h, 0, sizeof h); memcpy(h.magic, "UKPMTAB1", 8);
  h.m = (u64)M; h.closed = (u64)CLOSED; h.sym = (u64)SYM; h.depth = (u64)depth; h.check = pmCheck(PM);
  for (auto& v : PM) h.n += v.size();
  bool ok = fwrite(&h, sizeof h, 1, f) == 1;
  for (auto& v : PM) ok = ok && fwrite(v.data(), 1, v.size(), f) == v.size();
  ok = (fclose(f) == 0) && ok;
  if (!ok || rename(tmp.c_str(), path.c_str()) != 0) unlink(tmp.c_str());
}

// Predicted size of layer r+1 from the sizes of layers r and r-1 (it only sizes
// the hash table; a table that turns out too small is rebuilt bigger).  The
// growth factor shrinks quickly from row to row: its logarithm at least halves
// at first, and from the fifth layer on it drops to less than a third (widths
// 9 to 13: factors of about 8, 2.4, 1.17, 1.03 at width 13).
static double predictNext(int r, size_t cur, size_t prev) {
  if (r < 2 || !prev) return 0;
  double ratio = (double)cur / (double)prev;
  return 1.08 * (double)cur * std::pow(ratio, r >= 4 ? 0.35 : 0.5);
}

// The top half: the complete layers of row lines 0..K and their projections.
struct FastRelaxed {
  int K = -1;
  std::vector<Buf> F;                                 // unpruned layers 0..K
  std::vector<std::vector<std::vector<int8_t>>> PM;   // projections of layers 0..K
  std::vector<size_t> sz;                             // their sizes (a layer may be on disk only, see -lowmem)
};
// -lowmem: only the layers that are being used are held in memory; the others
// are read back from the cache directory when they are needed.  This is what
// makes 14 columns fit: there a single layer takes over 200 GB.
static bool LOWMEM = false;
// make sure layer m is in memory (a no-op unless -lowmem has put it away)
static void ensureLayer(FastRelaxed& R, int m) {
  if (R.F[m].p) return;
  double t0 = now();
  if (!loadLayer(m, R.F[m])) fatal("cannot read a layer back from the cache directory");
  if (SPLIT && !isSorted(R.F[m])) sortBuf(R.F[m]);
  if (VERBOSE) fprintf(stderr, "      layer %d read back  (%.1f GB, %.0fs)\n", m, R.F[m].size() * 8 / 1e9, now() - t0);
}
// -lowmem: release layer m (it stays on disk).  Layer 0 and the last layer are always kept.
static void dropLayer(FastRelaxed& R, int m) {
  if (LOWMEM && m != 0 && m != R.K) R.F[m].release();
}

// the bit masks of a pattern key: squares, gaps, the low bit of every square, all positions
static void setPatternMasks() {
  SQMASK = GAPMASK = LOWSQ = 0;
  for (int c = 0; c < M; c++) { SQMASK |= (u64)3 << (4 * c); LOWSQ |= (u64)1 << (4 * c); }
  for (int g = 0; g < M - 1; g++) GAPMASK |= (u64)3 << (4 * g + 2);
  PATMASK = ((u64)1 << (2 * P)) - 1;
}

// Compute (or read from the cache) the complete layers F_0 .. F_K, K = ceil(N/2) - 1, and their
// projections.
static void fastTopHalf(FastRelaxed& R) {
  double t0 = now();
  setPatternMasks();
  R.K = std::max(0, (N + 1) / 2 - 1);
  R.F.assign(R.K + 1, Buf());
  // row line 0: the empty row, no endpoint used (closed tours: both "used"), no moves
  R.F[0] = Buf::make(1);
  R.F[0].p[0] = ((u64)(CLOSED ? 2 : 0) << (2 * P)) << 8;
  R.sz.assign(R.K + 1, 0); R.sz[0] = 1;
  if (LOWMEM) {
    if (CACHE.empty()) fatal("-lowmem needs -cache DIR");
    R.PM.resize(R.K + 1);
    // Layer by layer: get the projections of layer m (from the cache, or by building them, for
    // which the layer has to be in memory), then make layer m+1 unless the cache has it already.
    // A layer is loaded only if one of the two needs it, and released as soon as it is done with.
    for (int m = 0; m <= R.K; m++) {
      size_t nn = 0;
      bool nextThere = m < R.K && layerOnDisk(m + 1, &nn);
      bool havePM = loadPM(m, R.PM[m]);
      if (!havePM || (m < R.K && !nextThere) || m == R.K) ensureLayer(R, m);
      if (R.F[m].p) R.sz[m] = R.F[m].size();
      if (!havePM) { buildPM(R.F[m], R.PM[m]); savePM(m, R.PM[m]); }
      if (m == R.K) break;
      if (nextThere) {
        R.sz[m + 1] = nn;
        if (VERBOSE) fprintf(stderr, "  top half row %2d -> %2d: %12zu patterns  (in the cache, %.1fs)\n", m, m + 1, nn, now() - t0);
      } else {
        u64 nl = 0, nw = 0;
        double ns = (double)std::max<size_t>(1, R.sz[m]);
        double expect = predictNext(m, R.sz[m], m ? R.sz[m - 1] : 0);
        fastStep(R.F[m], m, R.F[m + 1], 0, nullptr, &nl, expect, SPLIT, &nw);
        dropLayer(R, m);                               // make room for sorting the new layer
        if (SPLIT) sortBuf(R.F[m + 1]);
        R.sz[m + 1] = R.F[m + 1].size();
        if (VERBOSE) fprintf(stderr, "  top half row %2d -> %2d: %12zu patterns  (per pattern: %.1f left steps, %.1f inserts; %.1fs)\n", m, m + 1, R.sz[m + 1], nw / ns, nl / ns, now() - t0);
        if (!saveLayer(m + 1, R.F[m + 1])) fatal("-lowmem: could not write a layer to the cache directory");
      }
      dropLayer(R, m);
    }
    if (VERBOSE) fprintf(stderr, "  top half ready  (%.1fs)\n", now() - t0);
    return;
  }
  // normal mode: all layers stay in memory
  for (int r = 0; r < R.K; r++) {
    if (loadLayer(r + 1, R.F[r + 1])) {
      if (SPLIT && !isSorted(R.F[r + 1])) sortBuf(R.F[r + 1]);
      if (VERBOSE) fprintf(stderr, "  top half row %2d -> %2d: %12zu patterns  (read from cache, %.1fs)\n", r, r + 1, R.F[r + 1].size(), now() - t0);
      continue;
    }
    u64 nl = 0, nw = 0;
    double expect = predictNext(r, R.F[r].size(), r ? R.F[r - 1].size() : 0);
    fastStep(R.F[r], r, R.F[r + 1], 0, nullptr, &nl, expect, SPLIT, &nw);
    if (SPLIT) sortBuf(R.F[r + 1]);
    if (VERBOSE) {
      double ns = (double)std::max<size_t>(1, R.F[r].size());
      if (SPLIT) fprintf(stderr, "  top half row %2d -> %2d: %12zu patterns  (per pattern: %.1f left steps, %.1f inserts; %.1fs)\n", r, r + 1, R.F[r + 1].size(), nw / ns, nl / ns, now() - t0);
      else fprintf(stderr, "  top half row %2d -> %2d: %12zu patterns  (%.1f leaves/pattern, %.1fs)\n", r, r + 1, R.F[r + 1].size(), nl / ns, now() - t0);
    }
    saveLayer(r + 1, R.F[r + 1]);
  }
  for (int m = 0; m <= R.K; m++) R.sz[m] = R.F[m].size();
  R.PM.resize(R.K + 1);
  for (int m = 0; m <= R.K; m++) buildPM(R.F[m], R.PM[m]);
  if (VERBOSE) fprintf(stderr, "  projections built  (%.1fs)\n", now() - t0);
}

// -step m: one row step of the top half, from layer m (read from the -cache directory) to
// layer m+1.  Nothing is searched or saved; the number of patterns and the checksum of the new
// layer are printed in the format of layerhdr.py (with -part: those of the part).
static int runStep(int m) {
  double t0 = now();
  setPatternMasks();
  Buf src, dst;
  if (!loadLayer(m, src)) fatal("-step: layer m is not in the cache directory, or the file is damaged");
  if (SPLIT && !isSorted(src)) sortBuf(src);
  if (VERBOSE) fprintf(stderr, "  layer %d read: %zu patterns  (%.0fs)\n", m, src.size(), now() - t0);
  // the size of the table: predicted as in fastTopHalf if the header of layer m-1 is there,
  // otherwise 1.25 times layer m (enough for the later layers, which grow little; a table
  // that turns out too small is made again bigger)
  size_t prev = 0;
  double expect = (m > 0 && layerOnDisk(m - 1, &prev)) ? predictNext(m, src.size(), prev) : 0;
  if (expect <= 0) expect = 1.25 * (double)src.size();
  u64 nl = 0, nw = 0;
  fastStep(src, m, dst, 0, nullptr, &nl, expect / NPART, SPLIT, &nw);
  double ns = (double)std::max<size_t>(1, src.size());
  printf("w%d %s %s F%d", M, CLOSED ? "closed" : "open", SYM ? "sym" : "nosym", m + 1);
  if (NPART > 1) printf(" part %d/%d", PART, NPART);
  printf("  n=%zu  check=%016llx   [%s step, %.1f %s/pattern, %.1fs]\n", dst.size(), (unsigned long long)layerCheck(dst),
         SPLIT ? "split" : "plain", nl / ns, SPLIT ? "inserts" : "leaves", now() - t0);
  return 0;
}
// The largest target for which the first deep row has any candidate at all
// (found in one pass, with the best value so far as the bound).  Targets above
// it cannot succeed, so the search for the optimum starts here.
// (The sink gets the value of every branch that survives -- its moves plus the projection for
// its complete gap pattern -- and raises the common best value and the search's own cut.)
struct MaxSink {
  std::atomic<int>* best; int* cut; const int8_t* pm;
  inline void leaf(const RW2& w) {
    int v = (int)w.g + pm[(size_t)w.gcode * 3 + (CLOSED ? 2 : 2 - w.nends)];
    int b = best->load(std::memory_order_relaxed);
    while (v > b && !best->compare_exchange_weak(b, v, std::memory_order_relaxed)) {}
    *cut = std::max(v, b) + 1;
  }
};
static int firstTarget(FastRelaxed& R) {
  int K = std::max(0, (N + 1) / 2 - 1);
  if (K > R.K) fatal("top half not deep enough");
  // the first deep row is row line K+1; its mirror layer has depth N-1-(K+1) = N-2-K
  if (K + 1 > N - 1) return 1 << 20;                 // no deep row: nothing to say
  ensureLayer(R, K);
  const Buf& src = R.F[K];
  const std::vector<int8_t>* PM = R.PM[N - 2 - K].data();
  std::atomic<int> best(0);
  parallelFor(src.size(), 4096, [&](int, size_t b, size_t e) {
    MaxSink s; RDFS2<MaxSink> d(s); s.best = &best; s.cut = &d.T; s.pm = PM[M - 1].data(); d.PM = PM;
    for (size_t i = b; i < e; i++) {
      d.T = best.load(std::memory_order_relaxed) + 1;
      // quick test before decoding, as in fastStep: G + all the row could emit + best projection
      u64 key = src[i] >> 8; int en = (int)((key >> (2 * P)) & 3);
      int deg = __builtin_popcountll(key & LOWSQ) + 2 * __builtin_popcountll((key >> 1) & LOWSQ);
      if ((int)(src[i] & 255) + 2 * M - deg + PM[0][CLOSED ? 2 : 2 - en] < d.T) continue;
      RW2 w = d.load(src[i], K); d.rec(0, w);
    }
  });
  dropLayer(R, K);
  return best.load();
}

// The patterns that can occur in a relaxed solution with >= T moves, row by
// row, with G (most moves above) and H (most moves that can be added below).
// Returns false if there is no relaxed solution with >= T moves.
// For a pattern with G + H >= T the value H does not depend on T (it is the
// best compatible partner outright), so the result for T also contains, as the
// entries with G + H >= T', the result for every T' >= T.
static bool collectUseful(FastRelaxed& R, int T, std::vector<std::vector<Useful>>& U) {
  double t0 = now();
  int K = std::max(0, (N + 1) / 2 - 1);             // the top-half layers 0..K do not depend on N
  if (K > R.K) fatal("top half not deep enough");
  U.assign(N, std::vector<Useful>());
  // deep layers by branch and bound
  std::vector<Buf> D(N);                            // D[k], k = K+1 .. N-1
  ensureLayer(R, K);
  struct Rel { std::vector<Buf>& d; FastRelaxed& R; int K; ~Rel() { for (auto& b : d) b.release(); dropLayer(R, K); } } rel{D, R, K};
  // candidates of row line k from those of row line k-1 (from the complete layer F_K for the
  // first one), pruned with the projections of the mirror layer F_{N-1-k}
  for (int k = K + 1; k <= N - 1; k++) {
    const Buf& src = (k == K + 1) ? R.F[K] : D[k - 1];
    fastStep(src, k - 1, D[k], T, R.PM[N - 1 - k].data(), nullptr);
    if (D[k].empty()) return false;
    if (VERBOSE) fprintf(stderr, "  target %d: deep row %2d: %10zu candidates  (%.1fs)\n", T, k, D[k].size(), now() - t0);
  }
  // join row line k with its mirror depth m = N-1-k: H for the candidates of line k (hq), and
  // the useful patterns of row line m with their H (appended to U[m])
  for (int k = K + 1; k <= N - 1; k++) {
    int m = N - 1 - k;
    std::vector<int16_t> hq;
    ensureLayer(R, m);
    joinLayers(R.F[m], D[k], T, U[m], hq);
    if (m != K) dropLayer(R, m);
    for (size_t i = 0; i < D[k].size(); i++) if (hq[i] >= 0) U[k].push_back({D[k][i] >> 8, (uint8_t)(D[k][i] & 255), hq[i]});
  }
  if (N - 1 - K == K) {                              // odd N: the middle row is its own mirror
    // C = the patterns of F_K that can have a partner at all: G + projection of F_K itself >= T
    std::vector<std::vector<u64>> loc(NT);
    const std::vector<int8_t>& pm = R.PM[K][M - 1];
    parallelFor(R.F[K].size(), 1 << 14, [&](int t, size_t b, size_t e) {
      for (size_t i = b; i < e; i++) {
        u64 key = R.F[K][i] >> 8; int G = (int)(R.F[K][i] & 255); int en = (int)((key >> (2 * P)) & 3);
        if (G + pm[(size_t)gapCode(key & PATMASK) * 3 + (CLOSED ? 2 : 2 - en)] >= T) loc[t].push_back(R.F[K][i]);
      }
    });
    size_t nc = 0; for (auto& v : loc) nc += v.size();
    if (nc == 0) return false;
    Buf C = Buf::make(nc); nc = 0;
    for (auto& v : loc) for (u64 x : v) C.p[nc++] = x;
    std::vector<int16_t> hq;
    joinLayers(R.F[K], C, T, U[K], hq);
    if (VERBOSE) fprintf(stderr, "  target %d: middle row %2d: %10zu candidates\n", T, K, C.size());
    C.release();
  }
  for (int r = 0; r < N; r++) if (U[r].empty()) return false;
  return true;
}
// The bound tables for target T, from the useful patterns of a target <= T: per row line the
// patterns with G + H >= T, with their H.  hmax[r] is the largest H of row line r.  Returns
// false if some row line has none left (then no relaxed solution has T moves).
static bool boundTables(const std::vector<std::vector<Useful>>& U, int T, std::vector<Table>& bound, std::vector<int>& hmax) {
  for (auto& b : bound) b.release();
  bound.clear();
  std::vector<size_t> cnt(N, 0);
  for (int r = 0; r < N; r++) {
    for (auto& u : U[r]) cnt[r] += ((int)u.G + u.H >= T);
    if (!cnt[r]) return false;
  }
  bound.assign(N + 1, Table()); hmax.assign(N + 1, -1);
  for (int r = 0; r < N; r++) {
    bound[r].alloc(pow2ceil(std::max<size_t>(16, cnt[r] * 2)));
    for (auto& u : U[r]) if ((int)u.G + u.H >= T) {
      if (u.H > 255) fatal("bound value exceeds 255");
      bound[r].insertMax(u.key, (uint8_t)u.H); hmax[r] = std::max(hmax[r], (int)u.H);
    }
    if (VERBOSE) fprintf(stderr, "  target %d: bound row %2d: %8zu useful patterns, Hmax=%d\n", T, r, cnt[r], hmax[r]);
  }
  bound[N].alloc(16);
  return true;
}
// bound tables for target T; returns false if the relaxed problem itself has no solution >= T
static bool fastBounds(FastRelaxed& R, int T, std::vector<Table>& bound, std::vector<int>& hmax) {
  for (auto& b : bound) b.release();
  bound.clear();
  std::vector<std::vector<Useful>> U;
  return collectUseful(R, T, U) && boundTables(U, T, bound, hmax);
}

// =========================================================================================
//  The exact program                                                    [header, 5, 6 and 9]
// =========================================================================================
// Row by row: every state of the current layer is expanded (LDFS); completed paths raise
// gbest; the new states form the next layer.
//     T == 0   nothing is pruned (-full);
//     T  > 0   a new state is kept only if the bound table of its row line allows T moves.
// keep, if given, receives all layers (needed to print a path); peak the largest layer size.
// Returns the largest number of moves of a completed path (in pruned mode this is meaningful
// only as "reached T or not").
static int solveLabeled(int T, std::vector<Table>* bound, std::vector<int>* hmax, std::vector<Layer>* keep, size_t* peak) {
  double t0 = now();
  // row line 0: the empty row, no moves
  Layer cur; cur.keys.push_back(0); cur.vals.push_back(0);
  std::atomic<int> gbest(0);
  if (peak) *peak = 0;
  size_t prevSize = 0;
  for (int r = 0; r < N; r++) {
    if (peak) *peak = std::max(*peak, cur.size());
    bool lastRow = (r == N - 1);
    // predicted size of the next layer (layers grow by a shrinking factor)
    double pred = cur.size() * 4.0;
    if (T == 0) pred = (r >= 2 && prevSize > 0) ? 1.1 * cur.size() * std::min(8.0, std::max(1.2, (double)cur.size() / prevSize)) : cur.size() * 100.0;
    size_t cap = std::max<size_t>(minCap(), (size_t)(pred / 0.75));
    (void)cap;
    size_t curSize = cur.size(); prevSize = curSize;
    Layer nxt; u64 leaves = 0, kept = 0;
    for (;;) {
#ifdef WIDE
      std::vector<LMap> tb(NT);
      Guard guard; guard.limit = ~(u64)0;
#else
      Table tb; tb.alloc(lastRow ? 16 : cap);
      Guard guard; guard.limit = guardLimit(cap, 0.8);
#endif
      std::atomic<u64> aleaves(0), akept(0);
      parallelFor(cur.size(), 64, [&](int tid, size_t b, size_t e) {
        LFwdSink s; s.guard = &guard; s.lastRow = lastRow; s.T = T;
#ifdef WIDE
        s.next = &tb[tid];
#else
        (void)tid; s.next = &tb;
#endif
        if (T > 0 && !lastRow) s.bound = &(*bound)[r + 1];
        LDFS<LFwdSink> d(s);
        // Cut inside the row: a state of the next row line needs g + H >= T, and H is at most
        // hmax[r+1] there, so a branch that cannot reach T - hmax[r+1] moves is hopeless.  On the
        // last row nothing more can be added: only completed paths with at least T moves count.
        if (T > 0 && !lastRow) d.cut = T - std::max(0, (*hmax)[r + 1]);
        if (T > 0 && lastRow) d.cut = T;
        for (size_t i = b; i < e && !guard.isOver(); i++) { LW w = d.load(cur.keys[i], cur.vals[i], r); d.rec(0, w); }
        s.flush();
        int gb = gbest.load(); while (s.best > gb && !gbest.compare_exchange_weak(gb, s.best)) {}
        aleaves += s.leaves; akept += s.kept;
      });
#ifndef WIDE
      // table too full: do the row again with a bigger one
      if (guard.isOver()) { tb.release(); cap = cap + cap / 2; if (VERBOSE) fprintf(stderr, "    (table too small, retrying with %zu slots)\n", cap); continue; }
#endif
      if (keep) keep->push_back(std::move(cur));
      cur = Layer();                          // free the old layer before materialising the new one
#ifdef WIDE
      if (!lastRow) {                         // merge the per-thread maps: sort, keep the best count of every state
        std::vector<std::pair<LKey, uint8_t>> all;
        for (auto& m : tb) { all.insert(all.end(), m.begin(), m.end()); LMap().swap(m); }
        std::sort(all.begin(), all.end());
        for (size_t i = 0; i < all.size(); i++)
          if (i + 1 == all.size() || all[i + 1].first != all[i].first) { nxt.keys.push_back(all[i].first); nxt.vals.push_back(all[i].second); }
      }
#else
      if (!lastRow) extract(tb, nxt);
      tb.release();
#endif
      leaves = aleaves; kept = akept; break;
    }
    if (VERBOSE)
      fprintf(stderr, "  row %2d: %12zu states -> %12zu  (leaves %llu, kept %llu)  best so far %d  (%.1fs)\n", r, curSize,
              nxt.size(), (unsigned long long)leaves, (unsigned long long)kept, gbest.load(), now() - t0);
    cur = std::move(nxt);
  }
  return gbest.load();
}

// =========================================================================================
//  Printing an optimal path (-w)                                             [header, 12]
// =========================================================================================
struct Edge { int r1, c1, r2, c2; };
// turn the recorded moves of one row (square c, move k) into edges between squares
static void addEdges(std::vector<Edge>& out, int row, const EdgeRec& er) {
  for (int i = 0; i < er.ne; i++) {
    int c = er.ef[i], k = er.ek[i];
    static const int DR[4] = {1, 2, 2, 1}, DC[4] = {-2, -1, 1, 2};
    out.push_back({row, c, row + DR[k], c + DC[k]});
  }
}
// Find the moves of a path with `best` moves from the layers kept by the pruned search.
static bool witness(const std::vector<Layer>& layers, int best, std::vector<Edge>& edges) {
  int R = (int)layers.size();
  std::vector<LKey> chain(R, 0); std::vector<int> cval(R, 0);
  int rEnd = -1;
  // 1. a state from which a path with exactly `best` moves is completed within one row
  for (int r = 0; r < R && rEnd < 0; r++)
    for (size_t i = 0; i < layers[r].size(); i++) {
      FindCompleteSink s; s.target = best; LDFS<FindCompleteSink> d(s);
      LW w = d.load(layers[r].keys[i], layers[r].vals[i], r); d.rec(0, w);
      if (s.found) { rEnd = r; chain[r] = layers[r].keys[i]; cval[r] = layers[r].vals[i]; break; }
    }
  if (rEnd < 0) return false;
  // 2. walk back: a state of the row line above that produces chain[r] with the right count
  for (int r = rEnd; r >= 1; r--) {
    std::atomic<bool> found(false);
    parallelFor(layers[r - 1].size(), 64, [&](int, size_t b, size_t e) {
      for (size_t i = b; i < e && !found.load(std::memory_order_relaxed); i++) {
        if (layers[r - 1].vals[i] > cval[r]) continue;
        FindLeafSink s; s.targetKey = chain[r]; s.targetVal = cval[r]; LDFS<FindLeafSink> d(s);
        LW w = d.load(layers[r - 1].keys[i], layers[r - 1].vals[i], r - 1); d.rec(0, w);
        if (s.found) { bool exp = false; if (found.compare_exchange_strong(exp, true)) { chain[r - 1] = layers[r - 1].keys[i]; cval[r - 1] = layers[r - 1].vals[i]; } }
      }
    });
    if (!found.load()) return false;
  }
  // 3. replay the chain from the empty board downwards, recording the moves.  A stored key may
  //    be the mirror image of the state actually reached, so each step continues from the state
  //    as it really came out (s.actual), which keeps all rows in one orientation.
  LKey A = chain[0];
  for (int r = 0; r < rEnd; r++) {
    FindLeafSink s; s.targetKey = chain[r + 1]; s.targetVal = cval[r + 1]; LDFS<FindLeafSink> d(s);
    LW w = d.load(A, cval[r], r); d.rec(0, w);
    if (!s.found) return false;
    addEdges(edges, r, s.er); A = s.actual;
  }
  FindCompleteSink s; s.target = best; LDFS<FindCompleteSink> d(s);
  LW w = d.load(A, cval[rEnd], rEnd); d.rec(0, w);
  if (!s.found) return false;
  addEdges(edges, rEnd, s.er);
  return true;
}
// String the edges together into the path (starting from an endpoint) or the cycle, check that
// they form a single one of the right length, and print it: the WITNESS line and a diagram in
// which the squares are numbered in the order of the visit.
static bool printWitness(const std::vector<Edge>& edges, int best) {
  if ((int)edges.size() != best) { fprintf(stderr, "witness: wrong number of edges %zu\n", edges.size()); return false; }
  std::vector<std::vector<int>> adj(N * M);
  for (auto& e : edges) {
    if (e.r1 < 0 || e.r1 >= N || e.r2 < 0 || e.r2 >= N || e.c1 < 0 || e.c1 >= M || e.c2 < 0 || e.c2 >= M) return false;
    adj[e.r1 * M + e.c1].push_back(e.r2 * M + e.c2); adj[e.r2 * M + e.c2].push_back(e.r1 * M + e.c1);
  }
  int start = -1, any = -1;
  for (int v = 0; v < N * M; v++) {
    if (adj[v].size() > 2) return false;
    if (adj[v].size() == 1 && start < 0) start = v;
    if (adj[v].size() && any < 0) any = v;
  }
  if (CLOSED) start = any;
  if (start < 0) return false;
  std::vector<int> seq; int prev = -1, cur = start;
  for (;;) {
    seq.push_back(cur);
    int nx = -1;
    for (int u : adj[cur]) if (u != prev) { nx = u; break; }
    if (nx < 0 || nx == start) break;
    prev = cur; cur = nx;
    if ((int)seq.size() > N * M) return false;
  }
  if ((int)seq.size() != (CLOSED ? best : best + 1)) { fprintf(stderr, "witness: not a single %s\n", CLOSED ? "cycle" : "path"); return false; }
  printf("WITNESS %d %d %s %d :", M, N, CLOSED ? "closed" : "open", best);
  for (int v : seq) printf(" %d,%d", v / M, v % M);
  printf("\n");
  std::vector<int> ord(N * M, -1);
  for (size_t i = 0; i < seq.size(); i++) ord[seq[i]] = (int)i + 1;
  for (int r = 0; r < N; r++) {
    printf("   ");
    for (int c = 0; c < M; c++) { if (ord[r * M + c] < 0) printf("   ."); else printf(" %3d", ord[r * M + c]); }
    printf("\n");
  }
  return true;
}

// =========================================================================================
//  Command line                                                              [header, 9]
// =========================================================================================
int main(int argc, char** argv) {
  if (argc < 3) {
    fprintf(stderr,
            "usage: %s COLS ROWS[,ROWS...] [open|closed] [options]\n"
            "  (default)   find the maximum (relaxed-bound pruning, meet-in-the-middle bounds)\n"
            "  -T t        only decide whether a path with >= t moves exists\n"
            "  -full       exhaustive DP without any pruning\n"
            "  -slow       compute the bounds by the plain forward/backward relaxed DP instead\n"
            "  -cmp        with -T: check that both bound computations agree\n"
            "  -w          print an explicit optimal path\n"
            "  -cache DIR  keep the top-half layers of the default mode in DIR and reuse them\n"
            "  -low L      default mode: only look for solutions with >= L moves (one pass over the layers);\n"
            "              with a list of ROWS, L may be a list as well\n"
            "  -io n       threads used to read cache files (default 8; 1 suits a hard disk)\n"
            "  -lowmem     with -cache: hold only the layers in use in memory (for 14 columns)\n"
            "  -nosplit    expand rows in one piece (the older, slower row step)\n"
            "  -step m     with -cache: only one row step, layer m+1 from layer m (prints its size and checksum)\n"
            "  -part i/n   with -step: keep only part i of n of the new layer (by hash); the n parts add up to it\n"
            "  -t n        threads      -nosym  no mirror symmetry      -q  quiet\n", argv[0]);
    return 1;
  }
  // COLS, the list of ROWS (N = the largest, which determines how deep the top half goes)
  M = atoi(argv[1]);
  std::vector<int> rowsList;
  for (const char* q = argv[2]; *q;) { rowsList.push_back(atoi(q)); while (*q && *q != ',') q++; if (*q == ',') q++; }
  N = rowsList.empty() ? 0 : *std::max_element(rowsList.begin(), rowsList.end());
  int T = 0, step = -1; bool full = false, wantW = false, slow = false, cmp = false;
  NT = std::max(1u, std::thread::hardware_concurrency());
  // options
  for (int i = 3; i < argc; i++) {
    std::string a = argv[i];
    if (a == "closed") CLOSED = true;
    else if (a == "open") CLOSED = false;
    else if (a == "-T" && i + 1 < argc) T = atoi(argv[++i]);
    else if (a == "-t" && i + 1 < argc) NT = atoi(argv[++i]);
    else if (a == "-nosym") SYM = false;
    else if (a == "-full") full = true;
    else if (a == "-slow") slow = true;
    else if (a == "-cmp") cmp = true;
    else if (a == "-w") wantW = true;
    else if (a == "-q") VERBOSE = false;
    else if (a == "-cache" && i + 1 < argc) CACHE = argv[++i];
    else if (a == "-progress" && i + 1 < argc) PROGRESS_SECS = atof(argv[++i]);
    else if (a == "-nothp") USE_THP = false;
    else if (a == "-nosplit") SPLIT = false;
    else if (a == "-low" && i + 1 < argc) { for (const char* q = argv[++i]; *q;) { LOWS.push_back(atoi(q)); while (*q && *q != ',') q++; if (*q == ',') q++; } }
    else if (a == "-io" && i + 1 < argc) IOTHREADS = std::max(1, atoi(argv[++i]));
    else if (a == "-lowmem") LOWMEM = true;
    else if (a == "-split" && i + 1 < argc) SPLITAT = atoi(argv[++i]);
    else if (a == "-step" && i + 1 < argc) step = atoi(argv[++i]);
    else if (a == "-part" && i + 1 < argc) {
      if (sscanf(argv[++i], "%d/%d", &PART, &NPART) != 2 || NPART < 1 || PART < 0 || PART >= NPART) { fprintf(stderr, "-part needs i/n with 0 <= i < n\n"); return 1; }
    }
    else { fprintf(stderr, "unknown argument %s\n", a.c_str()); return 1; }
  }
  if (NPART > 1 && step < 0) { fprintf(stderr, "-part only works with -step\n"); return 1; }
  if (step >= 0 && (CACHE.empty() || step + 1 >= N || T > 0 || full || slow || cmp)) {
    fprintf(stderr, "-step m needs -cache DIR and 0 <= m < ROWS-1, and does not go with -T, -full, -slow or -cmp\n"); return 1;
  }
  // sanity checks and limits
  if (rowsList.size() > 1 && (T > 0 || full || slow || cmp)) { fprintf(stderr, "a list of ROWS only works in the default mode\n"); return 1; }
  if (LOWS.size() > 1 && LOWS.size() != rowsList.size()) { fprintf(stderr, "-low needs one value, or one for every height\n"); return 1; }
  if (M < 1 || M > MAXM || N < 1) { fprintf(stderr, "need 1 <= COLS <= %d\n", MAXM); return 1; }
  if (N * M > 250) { fprintf(stderr, "board too large: move counts are kept in 8 bits (need ROWS*COLS <= 250)\n"); return 1; }
  P = 2 * M - 1;
  {   // the state keys must fit: labeled states in 64 bits, relaxed patterns in 56 (they share a word with their value)
    unsigned __int128 w = 1;
    for (int p = 0; p < P; p++) w *= ((p & 1) ? 7 : 5);
#ifndef WIDE
    if (w > (unsigned __int128)~(u64)0) fatal("state keys do not fit in 64 bits at this width");
#endif
    if (w == 0 || 2 * P + 2 > 56) fatal("state keys do not fit at this width");
  }
  // weights of the positions in the key of a labeled state
  W[0] = 1; for (int p = 0; p < P; p++) W[p + 1] = W[p] * ((p & 1) ? 7 : 5);
  // -step: one row step of the top half and nothing else
  if (step >= 0) return runStep(step);
  double t0 = now();
  const char* kind = CLOSED ? "closed" : "open";
  std::vector<Layer> layers; size_t peak = 0; int best = 0;
  // -full: the exact program without pruning
  if (full) {
    best = solveLabeled(0, nullptr, nullptr, wantW ? &layers : nullptr, &peak);
    printf("%d x %d %s: max = %d   [exhaustive, peak %zu states, %.1fs]\n", M, N, kind, best, peak, now() - t0);
  } else if (cmp) {
    // -cmp: build the bound tables for T in both ways and compare them entry by entry (a debugging
    // aid: they must agree exactly)
    Relaxed R; relaxedForward(R); relaxedBackward(R, T);
    std::vector<Table> b1, b2; std::vector<int> h1, h2;
    buildBounds(R, T, b1, h1);
    FastRelaxed FR; fastTopHalf(FR);
    if (!fastBounds(FR, T, b2, h2)) {       // relaxed optimum < T: the tables are empty
      b2.assign(N + 1, Table()); h2.assign(N + 1, -1);
      for (auto& t : b2) t.alloc(16);
    }
    long diff = 0, tot = 0;
    for (int r = 0; r < N; r++) {
      for (int side = 0; side < 2; side++) {
        const Table& A = side ? b2[r] : b1[r]; const Table& B = side ? b1[r] : b2[r];
        for (size_t h = 0; h < A.cap; h++) {
          u64 k = A.keys[h].load(); if (!k) continue;
          tot++;
          if (B.lookup(k - 1) != (int)A.vals[h].load()) diff++;
        }
      }
      if (h1[r] != h2[r]) diff++;
    }
    printf("%d x %d %s T=%d: bound tables %s (%ld entries compared, %ld differences)\n", M, N, kind, T, diff ? "DIFFER" : "identical", tot, diff);
    return diff ? 3 : 0;
  } else if (!slow) {
    // default: bounds by meet in the middle
    FastRelaxed FR; fastTopHalf(FR);
    std::vector<Table> bound; std::vector<int> hmax;
    // -T: one question
    if (T > 0) {
      bool any = fastBounds(FR, T, bound, hmax);
      if (any) best = solveLabeled(T, &bound, &hmax, &layers, &peak);
      if (best >= T) printf("%d x %d %s: found %d >= target %d   [%.1fs]\n", M, N, kind, best, T, now() - t0);
      else { printf("%d x %d %s: NO solution with >= %d moves   [%s, peak %zu states, %.1fs]\n", M, N, kind, T, any ? "relaxed bound >= target" : "relaxed bound < target", peak, now() - t0); wantW = false; }
    } else {
      // The maximum, for every height of the list (one top half serves them all): try the targets
      // from the top downwards; the first one that is reached is the answer.
      for (size_t li = 0; li < rowsList.size(); li++) {
        N = rowsList[li];
        if (N < 1) continue;
        LOW = LOWS.empty() ? 0 : (LOWS.size() == 1 ? LOWS[0] : LOWS[li]);
        int ropt = -1; best = 0;
        std::vector<std::vector<Useful>> U; bool haveU = false;
        // -low: the useful patterns for target LOW contain those of every larger target
        if (LOW > 0) {                       // one pass for all targets >= LOW
          haveU = collectUseful(FR, LOW, U);
          if (!haveU) { printf("%d x %d %s: NO solution with >= %d moves   [relaxed bound < target, %.1fs]\n", M, N, kind, LOW, now() - t0); fflush(stdout); continue; }
        }
        // no path has more than N*M-1 moves (a tour: N*M), and nothing above firstTarget can succeed
        for (int t = std::min(std::min(250, CLOSED ? N * M : N * M - 1), firstTarget(FR)); t >= std::max(1, LOW); t--) {
          if (haveU ? !boundTables(U, t, bound, hmax) : !fastBounds(FR, t, bound, hmax)) continue;
          if (ropt < 0) ropt = t;
          layers.clear();
          best = solveLabeled(t, &bound, &hmax, &layers, &peak);
          if (VERBOSE) fprintf(stderr, "  target %d: %s (peak %zu states)\n", t, best >= t ? "FOUND" : "none", peak);
          if (best >= t) break;
          best = 0;
        }
        if (LOW > 0 && best == 0) printf("%d x %d %s: NO solution with >= %d moves   [relaxed bound %d, %.1fs]\n", M, N, kind, LOW, ropt, now() - t0);
        else printf("%d x %d %s: max = %d   [relaxed bound %d, %.1fs]\n", M, N, kind, best, ropt, now() - t0);
        if (li + 1 < rowsList.size() && wantW && best > 0) {
          std::vector<Edge> edges;
          if (!witness(layers, best, edges) || !printWitness(edges, best)) { printf("WITNESS reconstruction FAILED\n"); return 2; }
        }
        fflush(stdout);
      }
    }
    for (auto& b : bound) b.release();
  } else {
    // -slow: the same search with the bounds from the plain forward / backward computation
    Relaxed R; relaxedForward(R); relaxedBackward(R, T);
    if (VERBOSE) fprintf(stderr, "  relaxed optimum (upper bound) = %d  (%.1fs)\n", R.opt, now() - t0);
    std::vector<Table> bound; std::vector<int> hmax;
    if (T > 0) {
      buildBounds(R, T, bound, hmax);
      best = solveLabeled(T, &bound, &hmax, &layers, &peak);
      if (best >= T) printf("%d x %d %s: found %d >= target %d   [relaxed bound %d, %.1fs]\n", M, N, kind, best, T, R.opt, now() - t0);
      else { printf("%d x %d %s: NO solution with >= %d moves   [relaxed bound %d, peak %zu states, %.1fs]\n", M, N, kind, T, R.opt, peak, now() - t0); wantW = false; }
    } else {
      for (int t = R.opt; t >= 1; t--) {
        buildBounds(R, t, bound, hmax);
        layers.clear();
        best = solveLabeled(t, &bound, &hmax, &layers, &peak);
        if (VERBOSE) fprintf(stderr, "  target %d: %s (peak %zu states)\n", t, best >= t ? "FOUND" : "none", peak);
        if (best >= t) break;
        best = 0;
      }
      printf("%d x %d %s: max = %d   [relaxed bound %d, %.1fs]\n", M, N, kind, best, R.opt, now() - t0);
    }
    for (auto& b : bound) b.release();
  }
  // -w: an explicit optimal path (for a list of heights, the last one; the others were printed above)
  if (wantW && best > 0) {
    std::vector<Edge> edges;
    if (!witness(layers, best, edges) || !printWitness(edges, best)) { printf("WITNESS reconstruction FAILED\n"); return 2; }
  }
  return 0;
}
