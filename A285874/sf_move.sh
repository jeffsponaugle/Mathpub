#!/bin/bash
# Prints "<move>: <perft>" from Stockfish for the no-pawn start position after one first move.
#
# Usage:   ./sf_move.sh MOVE DEPTH     e.g. ./sf_move.sh h1h8 6
#          MOVE in UCI notation; DEPTH plies are counted after it, so DEPTH 6 gives that
#          move's share of A285877 a(7). Used for runs/stockfish_nopawns_d7_by_move.txt.
# Requires Stockfish at /opt/homebrew/bin/stockfish (Homebrew on Apple Silicon).
# Failure modes: Stockfish stops reading the move list at an illegal move, so a mistyped
#          MOVE silently gives the count for the start position. Prints an empty count if
#          Stockfish is missing.
FEN="rnbqkbnr/8/8/8/8/8/8/RNBQKBNR w KQkq - 0 1"
n=$(printf "position fen %s moves %s\ngo perft %s\nquit\n" "$FEN" "$1" "$2" | /opt/homebrew/bin/stockfish | awk "/Nodes searched/ {print \$3}")
echo "$1: $n"
