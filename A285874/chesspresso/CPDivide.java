// CPDivide.java - perft with the Chesspresso library, split by first move.
//
// Mirrors Sean A. Irvine's A048987 recursion in joeis (which produced the OEIS terms of
// A285873-A285878): Position.getAllMoves(), doMove(), undoMove(), counting every game that
// reaches the target ply. Each first move's subtree runs on its own thread.
//
// Usage: java -cp build CPDivide "<FEN>" depth threads [move ...]
//   Moves (from and to squares, e.g. e2e4, plus a promotion letter) are played first; the
//   resulting position's FEN is printed, then perft(depth) from it, split by move.
//
// Purpose in this project: to run Chesspresso itself, bugs included, and find where its
// counts differ from ours. It reproduced the old A285877 a(6) = 8509434855, and drilling
// down move by move led to the castling bug (see README.md):
//   java -cp build CPDivide "rnbqkbnr/8/8/8/8/8/8/RNBQKBNR w KQkq - 0 1" 6 14
//   java -cp build CPDivide "rnbqkbnr/8/8/8/8/8/8/RNBQKBNR w KQkq - 0 1" 5 14 h1h8
//
// Build (compiles the library sources and this file into build/):
//   javac -d build $(find Chesspresso-master/workspace/Chesspresso/src -name '*.java') CPDivide.java
// Output: "fen: <FEN>", one "<move>: <count>" line per legal move in Chesspresso's
// generation order, then "total: <sum>".
import chesspresso.Chess;
import chesspresso.move.Move;
import chesspresso.position.FEN;
import chesspresso.position.Position;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;

public class CPDivide {
  /**
   * Long algebraic (UCI) text of a Chesspresso move: from-square, to-square and a
   * lower-case promotion letter, e.g. "e2e4" or "a7a8q". Castling appears as the king's
   * move ("e8g8"), matching perft.cpp's --divide output so the two can be compared line
   * by line.
   *
   * @param m a move encoded as Chesspresso's short
   * @return the move text
   */
  static String str(short m) {
    String s = Chess.sqiToStr(Move.getFromSqi(m)) + Chess.sqiToStr(Move.getToSqi(m));
    if (Move.isPromotion(m)) s += Character.toLowerCase(Chess.pieceToChar(Move.getPromotionPiece(m)));
    return s;
  }

  /**
   * Counts the move sequences of exactly {@code depth} plies from {@code p}, exactly as
   * the original OEIS computation did: every move from getAllMoves() is made with
   * doMove(), counted recursively and taken back with undoMove(). It trusts Chesspresso's
   * move generator completely, which is the point.
   *
   * @param p the position; changed during the call and restored on return
   * @param depth plies to count; must be at least 0. A negative depth never reaches the
   *     base case and recurses until a game ends or the stack overflows.
   * @return perft(depth) as a long. Overflow above 9.2e18 is not checked; the depths
   *     used here stay below 10^12.
   * @throws Exception whatever Chesspresso throws for an illegal move, which would mean
   *     its generator produced one
   */
  static long perft(Position p, int depth) throws Exception {
    if (depth == 0) return 1;
    long n = 0;
    for (short m : p.getAllMoves()) {
      p.doMove(m);
      n += perft(p, depth - 1);
      p.undoMove();
    }
    return n;
  }

  /**
   * Builds a fresh position from a FEN and plays a list of moves on it. Each worker gets
   * its own Position this way, because Chesspresso positions are not thread-safe.
   *
   * @param fen the start position in FEN
   * @param moves moves in {@link #str} notation, played in order
   * @return the position after the moves
   * @throws IllegalArgumentException if a move is not among Chesspresso's legal moves;
   *     the message includes the position's FEN. Chesspresso throws if the FEN is invalid.
   */
  static Position at(String fen, List<String> moves) throws Exception {
    Position p = new Position(fen, true);
    for (String mv : moves) {
      Short found = null;
      for (short m : p.getAllMoves()) if (str(m).equals(mv)) found = m;
      if (found == null) throw new IllegalArgumentException("no move " + mv + " in " + FEN.getFEN(p));
      p.doMove(found);
    }
    return p;
  }

  /**
   * Command line: {@code CPDivide "<FEN>" depth threads [move ...]}. Plays the given moves,
   * prints the resulting FEN, then perft(depth - 1) after each legal move (one task per
   * move on a fixed thread pool) and their total, perft(depth).
   *
   * <p>Failure modes: missing or non-numeric arguments throw
   * ArrayIndexOutOfBoundsException or NumberFormatException. depth must be at least 1 (see
   * {@link #perft}). threads must be positive, or newFixedThreadPool throws. Any exception
   * in a task is rethrown by Future.get() and ends the program.
   */
  public static void main(String[] a) throws Exception {
    final String fen = a[0];
    final int depth = Integer.parseInt(a[1]);
    final int threads = Integer.parseInt(a[2]);
    final List<String> pre = Arrays.asList(a).subList(3, a.length);
    final Position root = at(fen, pre);
    System.out.println("fen: " + FEN.getFEN(root));
    final short[] moves = root.getAllMoves();
    final ExecutorService ex = Executors.newFixedThreadPool(threads);
    final List<Future<Long>> fs = new ArrayList<>();
    for (short m : moves) {
      final List<String> line = new ArrayList<>(pre);
      line.add(str(m));
      fs.add(ex.submit(() -> perft(at(fen, line), depth - 1)));
    }
    long total = 0;
    for (int i = 0; i < moves.length; i++) {
      final long c = fs.get(i).get();
      total += c;
      System.out.println(str(moves[i]) + ": " + c);
    }
    ex.shutdown();
    System.out.println("total: " + total);
  }
}
