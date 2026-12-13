cd ~/src/math/A061955 || exit 1
echo "HOST $(hostname) $(date '+%Y-%m-%d %H:%M:%S %Z') load $(cut -d' ' -f1-3 /proc/loadavg)"
ps -o args= -C concat | while read -r prog cmd seq lo hi rest; do
  echo "RUN $seq $lo $hi $(tail -1 runs/$seq/hits_$seq.txt.progress 2>/dev/null)"
done
