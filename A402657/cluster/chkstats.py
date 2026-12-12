# usage: chkstats.py lines-file   ->  "WxH largest_level transitions storageMB seconds threads" per class, from the checker's result lines
import re, sys
for l in open(sys.argv[1]):
    m = re.match(r'reducedclass (\d+)x\d+, bottom left (\d+) x (\d+): (\d+)\s+\(largest level (\d+) states, (\d+) states in all levels, (\d+) transitions, (\d+) threads, ([\d.]+) s, state storage peak (\d+) MB, peak RSS (\d+) MB', l)
    if m: print('%sx%s %s %s %s %s %s' % (m.group(2), m.group(3), m.group(5), m.group(7), m.group(10), m.group(9), m.group(8)))
