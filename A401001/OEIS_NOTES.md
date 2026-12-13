# OEIS notes (drafts)

These are drafts. Searches elsewhere reportedly went beyond 3.8×10^13; if so, quote
their bound in the A401001 comment instead of this one.

## A401001: suggested additions

```
%C Equivalently, numbers k such that A355034(k) > floor(sqrt(k)).
%C No more terms < 3.8*10^13. For 1650 < k < 3.8*10^13, A355034(k) <= 774, with
   equality at k = 26373933795300, while a term would require A355034(k) > sqrt(k).
%Y Cf. A355034.
```

## New: positions of records in A355034

```
%N Positions of records in A355034.
%S 2,8,16,64,114,294,366,1470,5670,7560,9480,13950,24150,173880,1730040,
   5442702,6725550,11822850,20123400,45213060,79734900,128788650,177707670,
   228208470,241204110,670095426,886813620,5117532420,10837556730,
   13389538470,373860921210,699311818590,7933830696330,25664636243610,
   26373933795300
%O 1,1
%C The terms 8, 16, 64, 114, 294, 366 and 1470 belong to A401001.
%C All terms beyond 64 are even. Since s_b(k) == k (mod b-1), a highly divisible
   k has a digit sum sharing a factor with b-1 in many bases b, so its least
   prime-digit-sum base tends to be large.
%e a(4) = 64: A355034(64) = 18, larger than A355034(n) for all 2 <= n < 64.
%o (PARI) a355034(n) = for(b=2, oo, if(isprime(sumdigits(n, b)), return(b)));
   r=0; for(n=2, 10^6, v=a355034(n); if(v>r, r=v; print1(n, ", ")))
%Y Cf. A355034, A401001, (record values: see below).
%K nonn,base
```

## New: record values in A355034

```
%N Record values in A355034.
%S 3,4,8,18,20,26,48,62,72,74,80,84,140,180,182,200,212,228,240,264,272,278,
   284,290,324,350,404,432,444,570,572,630,678,714,774
%O 1,1
%Y Cf. A355034, A401001, (positions: see above).
%K nonn,base
```

The %S line for the positions is a little over the usual ~260 characters; if
needed, keep the first 33 terms in %S and put all 35 in a b-file.

## How the data was computed

* Records for n < 10^9: sequential brute force in `ref.c` (`-R` and `-r` modes).
* Records for n >= 10^9: the `-L` logs of `a401001`, which contain every k with
  A355034(k) > 256 in the searched range, complete for k < 38357671346176.
* The two methods agree on all 8 records between 4.5·10^7 and 8.9·10^8.
* Up to n = 10^4 the records agree with the A355034 b-file.
* The final records (678, 714, 774) and the values 1650 -> 44, 3288 -> 56 and
  6240 -> 62 were rechecked individually by brute force.
