"""Static parity contract (#8626): scripts/config_check.py
identifier-decimal-escape item-sequence codelength profile
vs documented identifier-decimal-escape anchors.

Identifiers: ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr, ast.keyword.arg non-None; every
occurrence ordered by (lineno, col_offset) of owning
node, collection order tie-break; distinct
case-sensitively exactly as written. Sequence x_1..x_N,
N total, V distinct, f_i frequency, p_i=f_i/N,
V_k=#{f_i=k}, mu=N/V (0.0 if V==0), median type-7
Q(0.5), population std.

Plugin tuple: H=-sum p_i ln p_i (nats), bits H/ln2,
log10 H/ln10, effective exp(H), evenness H/ln V,
redundancy 1-evenness, gap ln V-H.

Primary DECIMAL-ESCAPE-model profile:
literal width Wlit=max(1,ceil(log2 V)) (0 if
V==0); symbols are distinct identifiers in
sorted order, index 0..V-1. File data =
symbols packed MSB-first at Wlit bits each:
data_bits=N*Wlit,
data_bytes=ceil(data_bits/8), byte-padding
bits=data_bytes*8-data_bits. One pinned
PEM-style decimal escape rendering (labelled
pinned rendering): header exactly
`-----BEGIN IDENTIFIERS-----` + CRLF; render
each data byte b as exactly 5 ASCII chars:
backslash, lowercase `d`, then 3 decimal
digits (000-255, zero-padded; labelled), no
separators; resulting ASCII body wrapped at
exactly 64 chars per physical line except
possibly the last (wrapping may split an
escape across lines, labelled), lines joined
CRLF, final line CRLF, no trailing
whitespace; footer exactly
`-----END IDENTIFIERS-----` + CRLF; no other
bytes (zero body lines and no final CRLF iff
data_bytes==0). Split rows pin header, header
CRLF, d chars, decimal-digit chars, backslash
chars, binary-digit chars, x chars,
octal-digit chars, hex-digit chars, other
body chars (binary-digit, x, octal-digit,
hex-digit and other are 0 in primary; body
chars = d+decimal-digit+backslash+
binary-digit+x+octal-digit+hex-digit+other,
total-digit chars = decimal-digit pinned in
field rows), line CRLFs (between body lines),
final CRLF, footer, footer CRLF (bits and
shares of B_decimal); inside the data, symbol
bits and byte padding are pinned in the
primary tuple, with body chars, escape count,
d/decimal-digit/backslash/binary-digit/x/
octal-digit/hex-digit/total-digit char
counts, decimal digit distribution (10
counts), first escape position (-1 if none),
line-break count, encoded content chars,
physical line count and max/mean physical
line length (excluding CRLF) pinned in the
field rows. Total bytes = header bytes +
encoded content chars + line breaks*2 + final
CRLF 2 (0 body bytes if no lines) + footer
bytes, where header/footer bytes include
their CRLF; B_decimal=8*total bytes.
Header/overhead field is B_decimal-data_bits
(container overhead, overhead share pinned);
payload is data_bits.

DECIMAL-ESCAPE tuple: primary (B_decimal, B_decimal/N,
data/N, redundancy vs H_bits, ratio, efficiency,
excess, overhead, payload=data_bits,
overhead/payload shares, symbols, literals,
rep=0, explicit=0, files, total blocks, extra
sections, covered=N, symbols/N, covered/N,
matches/symbols=0, ML/OF empty stats, charge
stats (Wlit), ML/OF/rep-slot/kind distributions,
split rows header/header_crlf/
dollar_chars/quote_chars/backslash_chars/
u_chars/x_chars/octal_digit_chars/
hex_digit_chars/other_body_chars/
line_crlfs/final_crlf/footer/footer_crlf,
(Wlit,line_size=64,window=64),
(files,total blocks,extra sections),
(symbols,files,covered), literal top/bottom-10
by frequency, decode (ok,covered,
consumed=B_decimal,trailing 0): verify
header/footer, strip line CRLFs, body length
== 5*data_bytes, parse consecutive 5-char
escapes (backslash + `d` + 3 decimal digits),
every decoded value must lie in 0..255
(reject 256-999), recover data bytes, decoded
byte count == data_bytes, re-encoding
recovered bytes under the pinned rendering
must reproduce pinned body exactly (canonical
check), reject non-decimal digits, missing
backslash or `d`, short escapes, non-ASCII
body chars, trailing whitespace and physical
lines over 64 chars,
concatenated data bytes
unpack Wlit symbols equals original, savings vs
fixed N*ceil(log2 V), stored 8+8N, 8N, ML/OF
class rows (all zero), entry/header-block/
extra-block/symbol/literal/rep/explicit/match/
covered counts+shares, (line_size=64,
window=64,trailer bytes=0,header line bytes),
per-entry (entry,positions,format,data_mode,
symbols,header bits,stored data bits,byte
padding bits,data_bytes) profile, (header bits,
overhead bits,line-break bits,label bits,byte
padding,line-break count,packed data bits,
data_bytes,overhead,overhead share,text bytes,
files,trailer bytes=0,files,label bytes,
data_bits,byte pad bits,line-break bits,dictionary
bits,text bytes,label bytes,files,field
rows incl dollar/quote/backslash/u/x/
octal-digit/escape-count/hex-digit-count/
distribution/other-body/
body-chars/first-escape-position and
max/mean physical
line length,data_bytes,data bytes plus
line-break count,subtotal bytes,
line-break count,total block count,dict bytes,
header values (header line,label,line size,
alphabet mode,line size,data_bytes,physical
line count,header line bytes,encoded content
chars,line-break count,byte padding,text
bytes,encoded content chars,physical line
count,escape count,footer
line bytes,footer line bytes,text bytes,line
size,data mode,header line bytes,byte padding),
header renderings, trailer values (physical
line count,encoded content chars,line-break
count,encoded content chars), trailer
renderings, magic
`-----BEGIN`, label bytes, line size 64, header
line bytes, trailer bytes=0, label,
(0,label bytes,0))); comparisons vs DECIMAL-ESCAPE, BINARY-ESCAPE,
HEX-ESCAPE, OCTAL-ESCAPE, SHELL-ESCAPE,
REGEX-ESCAPE, JS-ESCAPE,
CSS-ESCAPE, HTML-ENTITY, UNICODE-ESCAPE, UTF7, PUNYCODE,
PERCENT-ENCODING,
QUOTED-PRINTABLE, BASE91, Z85,
BASE45, BASE62,
BASE58, BASE85, BASE16, BASE32, BASE64, YENC,
XXE, UUE, HQX, HOG, GRP, WAD, PAK, ZOO,
ARC, LHA, ARJ, CAB, RAR, AR, CPIO, TAR, 7Z,
ZIP, ZLIB, GZIP, XZ, BZIP2, LZX, LZNT1, LZRW,
LZJB, LZF, LZMA, LZO, SNAPPY, LZ4, ZSTD,
BROTLI, DEFLATE, LZSS, LZW, LZ77,
adaptive-Huffman, Elias delta/gamma/omega,
package-merge L=10, Golomb m*, Huffman,
Shannon, fixed, 8N, arithmetic
ideal/terminated, adaptive-arithmetic
alpha=0.5, tANS, rANS, DMC, Re-Pair, CTW, PPM,
BWT-MTF, LZ78 as previously pinned; first/
last-10 symbols (index,entry,kind,start,1,
(identifier,symbol index),Wlit,cumulative data
bits); prefix rows k in
[1,2,4,8,16,32,64,128,256] k<=N plus N: full
binary-escape rendering recomputed per
prefix
(labelled), row (k,symbols,prefix bits,
prefix/k,prefix/k,successive diffs/ratios).

Variants rows (label,B,B/N,overhead,payload,
elements,matches=0,uncompressed=0,delta/ratio vs
primary B/N,decode): line=76; line=72 (exact
physical line slicing, labelled); no wrapping
(one physical line, labelled); wrap on escape
boundaries only, max 60 chars/line (labelled;
60 is a multiple of the 5-char escape, so no
escape is split); no zero-padding, minimal
decimal digits (1 digit for b<10, 2 for
b<100, else 3, labelled, decode by canonical
re-encoding, leading zeros rejected);
`&#DDD;` decimal entity of U+0100+b
(labelled, decimal digits counted in
decimal-digit chars, `&#;` in other body
chars); binary escape `\\b` + 8 binary digits
of raw byte b (labelled, binary digits in
binary-digit chars, `b` in other body chars);
hex escape `\\xXX` of raw byte b (labelled);
octal escape `\\OOO` of raw byte b
(labelled); shell ANSI-C escape
`$'\\u01XX'` of U+0100+b (labelled); regex
escape `\\x{1XX}` (labelled); JS escape
`\\u{1XX}` (labelled); CSS escape
`\\0001XX` (labelled); HTML entity `&#x1XX;`
(labelled); byte map chr(b) with printable
ASCII literal except backslash, and
control/non-ASCII bytes as pinned decimal
escapes (labelled, decode by pinned physical
line lengths since a literal space may end a
line); 4-byte double-SHA256 checksum appended
to data before mapping/encoding (labelled,
decode verifies and strips it, counts pinned
on data+checksum); LF line endings; longer
label `IDENTIFIERS DATA` (labelled); no
header/footer (labelled non-canonical);
header/footer excluded (same rendering,
pinned separately); CRLFs excluded (all CRLF
bytes dropped, decode by pinned physical line
lengths, labelled); container excluded
(data_bits only); data as 8-bit symbols
(data_bytes=N; decode pinned as computed,
false when V>256 since indices wrap mod 256);
data as UTF-8 identifier strings joined by
newline with trailing newline (labelled byte
count); data as sorted-distinct dictionary
plus Wlit symbol stream (dictionary bytes
labelled, dictionary = each distinct
identifier UTF-8 + newline); reversed;
hapax-merged; hapax-removed; dis-merged
(f_i<2 literally); frequency-capped 2/3/5
overflow. N/V rows: first/second-half,
even/odd positions. Hapax sensitivities:
drop-one-hapax-type, duplicate-hapax.

Entropy comparators (label,value bits,diff/ratio
vs H_bits,diff/ratio vs B_decimal/N,Basharin sd units;
raw rows as previously pinned):
REGEX-ESCAPE, JS-ESCAPE, CSS-ESCAPE,
HTML-ENTITY, UNICODE-ESCAPE, UTF7, PUNYCODE,
PERCENT-ENCODING,
QUOTED-PRINTABLE, BASE91, Z85, BASE45,
BASE62, BASE58, BASE85, BASE16, BASE32,
BASE64, YENC, XXE, UUE, HQX, HOG, GRP,
WAD, PAK, ZOO, ARC, LHA, ARJ, CAB, RAR,
AR, CPIO, TAR,
7Z, ZIP, ZLIB, GZIP, XZ, BZIP2, LZX,
LZNT1, LZRW, LZJB, LZF, LZMA, LZO, SNAPPY, LZ4,
ZSTD, BROTLI, DEFLATE, LZSS, LZW, LZ77,
adaptive-Huffman, Elias delta/gamma/omega,
package-merge L=10+L, Golomb+m*, tANS+E, rANS+E,
DMC+states, Re-Pair, CTW, PPM+escapes, BWT-MTF+
R/M, LZ78+normalized, Huffman, Shannon-length,
fixed, arithmetic ideal/terminated, adaptive
alpha=0.5, simple-good-turing/full,
stupid-backoff, Katz, Jelinek-Mercer,
Kneser-Ney/modified, Witten-Bell/full, Perks,
Laplace, Jeffreys, Wolpert-Wolf, NSB,
Miller-Madow, Panzeri-Treves, Grassberger,
Hausser-Strimmer, Chao-Shen, Basharin sd,
jackknife, Simpson, Gini-Simpson, Renyi-2,
Berger-Parker. Richness vs exp(H) and 2^(B_decimal/N)
as previously pinned. Shares
V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N.

Spectrum k=1..10 plus gt10: (k,V_k,type share,
token share,cumulative type/token,entropy
share/cumulative,DECIMAL-ESCAPE allocated-bits
share/cumulative of B_decimal (position charge: token
Wlit data bits per position, all container/
padding bits split over N, labelled),mean allocated
bits per token in class,mean first-occurrence
position).

Eligible f_i>=3: id,f_i,p_i,self-information,
entropy term/share,elements covering occurrences,
match-covered occurrences,allocated DECIMAL-ESCAPE bits/share
of B_decimal,leave-one-occurrence-out (first
occurrence removed) and leave-one-type-out
rebuilt H_bits,B_decimal/N plus delta/ratio each.
Aggregates, delta bands, top/bottom-10 by
frequency.

Also TTR/mu/median/pop-std, mean bands, top
shares, top/bottom-10, frequency-of-frequencies,
first/last-10, SHA-256, documented identifier-decimal-escape
anchors (exact; none invented). Floats 12dp; 0.0
on zero/non-positive denominator unless stated.
Stdlib only; target parsed as text, never
imported/executed.
"""
import ast
import hashlib
import heapq
import math
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REPO = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "config_check.py"

EXPECTED_TOTAL = 542
EXPECTED_DISTINCT = 132
EXPECTED_MAX_FREQUENCY = 27
EXPECTED_MAX_SORTED = ['report']
EXPECTED_MIN_FREQUENCY = 1
EXPECTED_MIN_SORTED = ['ArgumentParser',
 'Exception',
 'I',
 'Match',
 'OSError',
 'ValueError',
 '__doc__',
 '__file__',
 '__name__',
 'abs',
 'argparse',
 'bool',
 'dataclass',
 'default_factory',
 'description',
 'encoding',
 'ensure_ascii',
 'exit',
 'field',
 'fromstring',
 'indent',
 'isfinite',
 'len',
 'math',
 'parse_args',
 'resolve',
 'search',
 'splitlines',
 'strict',
 'strip',
 'sys']
EXPECTED_PLUGIN = (4.50586716263,
 6.50059221043,
 1.956873244919,
 90.54682884061,
 0.922803593934,
 0.077196406066,
 0.376934759957)
EXPECTED_DECIMAL = ((22816,
  42.09594095941,
  8.0,
  35.595348748979,
  6.475708611881,
  0.154423254648,
  19292.679021946868,
  18480,
  4336,
  0.809957924264,
  0.190042075736,
  542,
  542,
  0,
  0,
  1,
  2,
  0,
  542,
  1.0,
  1.0,
  0.0,
  (0.0, 0.0, 0, 0, 0.0),
  (0.0, 0.0, 0, 0, 0.0),
  (8.0, 8.0, 8, 8, 0.0),
  (),
  (),
  (),
  (('literal', 542, 1.0),),
  (('header', 216, 0.009467040673),
   ('header_crlf', 16, 0.000701262272),
   ('d_chars', 4336, 0.190042075736),
   ('decimal_digit_chars', 13008, 0.570126227209),
   ('backslash_chars', 4336, 0.190042075736),
   ('binary_digit_chars', 0, 0.0),
   ('x_chars', 0, 0.0),
   ('octal_digit_chars', 0, 0.0),
   ('hex_digit_chars', 0, 0.0),
   ('other_body_chars', 0, 0.0),
   ('line_crlfs', 672, 0.029453015428),
   ('final_crlf', 16, 0.000701262272),
   ('footer', 200, 0.008765778401),
   ('footer_crlf', 16, 0.000701262272)),
  (8, 64, 64),
  (1, 2, 0),
  (542, 1, 542),
  (('report', 27),
   ('float', 22),
   ('str', 21),
   ('text', 19),
   ('add', 17),
   ('int', 14),
   ('group', 11),
   ('ParseError', 9),
   ('Path', 9),
   ('args', 9)),
  (('ArgumentParser', 1),
   ('Exception', 1),
   ('I', 1),
   ('Match', 1),
   ('OSError', 1),
   ('ValueError', 1),
   ('__doc__', 1),
   ('__file__', 1),
   ('__name__', 1),
   ('abs', 1)),
  (True, 542, 22816, 0),
  (('fixed_length',
    4336.0,
    -18480.0,
    0.190042075736),
   ('stored', 4344.0, -18472.0, 0.190392706872),
   ('byte_8n', 4336.0, -18480.0, 0.190042075736)),
  (('ml_2', 0, 0.0),
   ('ml_3', 0, 0.0),
   ('ml_4_6', 0, 0.0),
   ('ml_7_12', 0, 0.0),
   ('ml_13_32', 0, 0.0),
   ('ml_33_plus', 0, 0.0)),
  (('of_1', 0, 0.0),
   ('of_2', 0, 0.0),
   ('of_3_4', 0, 0.0),
   ('of_5_8', 0, 0.0),
   ('of_9_32', 0, 0.0),
   ('of_33_plus', 0, 0.0)),
  (('entry', 1, 1.0),
   ('header_block', 2, 2.0),
   ('extra_block', 0, 0.0),
   ('token', 542, 1.0),
   ('literal', 542, 1.0),
   ('rep_match', 0, 0.0),
   ('explicit_match', 0, 0.0),
   ('match', 0, 0.0),
   ('covered', 542, 1.0)),
  (64, 64, 0, 29),
  ((0,
    542,
    'decimal',
    'wlit',
    542,
    232,
    4336,
    0,
    542),),
  (216,
   18480,
   336,
   88,
   0,
   42,
   4336,
   542,
   18480,
   0.809957924264,
   2852,
   1,
   0,
   1,
   11,
   4336,
   0,
   336,
   0,
   2852,
   (73, 68, 69, 78, 84, 73, 70, 73, 69, 82, 83),
   1,
   (('header', 29),
    ('data_bytes', 542),
    ('lines', 43),
    ('encoded_chars', 2710),
    ('line_breaks', 42),
    ('escape_count', 542),
    ('text_bytes', 2852),
    ('d_count', 542),
    ('decimal_digit_count', 1626),
    ('backslash_count', 542),
    ('binary_digit_count', 0),
    ('x_count', 0),
    ('octal_digit_count', 0),
    ('first_escape_pos', 0),
    ('max_line_len', 64),
    ('mean_line_len', 63.023255813953),
    ('hex_digit_count', 0),
    ('digit_distribution',
     (508,
      256,
      160,
      94,
      73,
      131,
      92,
      107,
      78,
      127)),
    ('other_body_chars', 0),
    ('body_chars', 2710),
    ('total_digit_count', 1626)),
   542,
   584,
   584,
   42,
   2,
   0,
   ('-----BEGIN IDENTIFIERS-----',
    'IDENTIFIERS',
    64,
    'primary',
    64,
    542,
    43,
    29,
    2710,
    42,
    0,
    2852,
    2710,
    43,
    542,
    27,
    27,
    2852,
    64,
    'wlit',
    29,
    0),
   ((73, 68, 69, 78, 84, 73, 70, 73, 69, 82, 83),
    (45, 45, 45, 45, 45, 66, 69, 71, 73, 78),
    (54, 52),
    (45,
     45,
     45,
     45,
     45,
     66,
     69,
     71,
     73,
     78,
     32,
     73,
     68,
     69,
     78,
     84,
     73,
     70,
     73,
     69,
     82,
     83,
     45,
     45,
     45,
     45,
     45),
    (45,
     45,
     45,
     45,
     45,
     69,
     78,
     68,
     32,
     73,
     68,
     69,
     78,
     84,
     73,
     70,
     73,
     69,
     82,
     83,
     45,
     45,
     45,
     45,
     45),
    (45, 45, 45, 45, 45, 69, 78, 68)),
   (43, 2710, 42, 2710),
   ((45,
     45,
     45,
     45,
     45,
     69,
     78,
     68,
     32,
     73,
     68,
     69,
     78,
     84,
     73,
     70,
     73,
     69,
     82,
     83,
     45,
     45,
     45,
     45,
     45,
     13,
     10),
    (73, 68, 69, 78, 84, 73, 70, 73, 69, 82, 83)),
   ('-----BEGIN',),
   11,
   64,
   29,
   0,
   'IDENTIFIERS',
   (0, 11, 0))),
 (('decimal', 22816.0, 0.0, 1.0, 0.0, 1.0),
  ('binary',
   45168.0,
   -22352.0,
   0.505136379738,
   22352.0,
   1.979663394109),
  ('hex',
   18336.0,
   4480.0,
   1.244328097731,
   -4480.0,
   0.803646563815),
  ('octal',
   18336.0,
   4480.0,
   1.244328097731,
   -4480.0,
   0.803646563815),
  ('shell',
   40704.0,
   -17888.0,
   0.560534591195,
   17888.0,
   1.784011220196),
  ('regex',
   31760.0,
   -8944.0,
   0.71838790932,
   8944.0,
   1.392005610098),
  ('js',
   31760.0,
   -8944.0,
   0.71838790932,
   8944.0,
   1.392005610098),
  ('css',
   31760.0,
   -8944.0,
   0.71838790932,
   8944.0,
   1.392005610098),
  ('hent',
   31760.0,
   -8944.0,
   0.71838790932,
   8944.0,
   1.392005610098),
  ('uesc',
   27280.0,
   -4464.0,
   0.836363636364,
   4464.0,
   1.195652173913),
  ('utf7',
   12400.0,
   10416.0,
   1.84,
   -10416.0,
   0.54347826087),
  ('puny',
   6656.0,
   16160.0,
   3.427884615385,
   -16160.0,
   0.291725105189),
  ('pct',
   9136.0,
   13680.0,
   2.497373029772,
   -13680.0,
   0.400420757363),
  ('qp',
   7040.0,
   15776.0,
   3.240909090909,
   -15776.0,
   0.308555399719),
  ('base91',
   5960.0,
   16856.0,
   3.828187919463,
   -16856.0,
   0.261220196353),
  ('z85',
   6064.0,
   16752.0,
   3.76253298153,
   -16752.0,
   0.265778401122),
  ('base45',
   7160.0,
   15656.0,
   3.186592178771,
   -15656.0,
   0.31381486676),
  ('base62',
   6464.0,
   16352.0,
   3.529702970297,
   -16352.0,
   0.283309957924),
  ('base58',
   6560.0,
   16256.0,
   3.478048780488,
   -16256.0,
   0.287517531557),
  ('base85',
   6048.0,
   16768.0,
   3.772486772487,
   -16768.0,
   0.26507713885),
  ('base16',
   9392.0,
   13424.0,
   2.42930153322,
   -13424.0,
   0.411640953717),
  ('base32',
   7648.0,
   15168.0,
   2.983263598326,
   -15168.0,
   0.335203366059),
  ('base64',
   6432.0,
   16384.0,
   3.547263681592,
   -16384.0,
   0.28190743338),
  ('yenc',
   5072.0,
   17744.0,
   4.498422712934,
   -17744.0,
   0.222300140252),
  ('xxe',
   6256.0,
   16560.0,
   3.647058823529,
   -16560.0,
   0.274193548387),
  ('uue',
   6256.0,
   16560.0,
   3.647058823529,
   -16560.0,
   0.274193548387),
  ('hqx',
   6720.0,
   16096.0,
   3.395238095238,
   -16096.0,
   0.294530154278),
  ('hog',
   4528.0,
   18288.0,
   5.038869257951,
   -18288.0,
   0.198457223001),
  ('grp',
   4592.0,
   18224.0,
   4.968641114983,
   -18224.0,
   0.20126227209),
  ('wad',
   4560.0,
   18256.0,
   5.00350877193,
   -18256.0,
   0.199859747546),
  ('pak',
   4944.0,
   17872.0,
   4.614886731392,
   -17872.0,
   0.216690042076),
  ('zoo',
   5056.0,
   17760.0,
   4.512658227848,
   -17760.0,
   0.22159887798),
  ('arc',
   4584.0,
   18232.0,
   4.977312390925,
   -18232.0,
   0.200911640954),
  ('lha',
   4648.0,
   18168.0,
   4.908777969019,
   -18168.0,
   0.203716690042),
  ('arj',
   5248.0,
   17568.0,
   4.34756097561,
   -17568.0,
   0.230014025245),
  ('cab',
   4976.0,
   17840.0,
   4.585209003215,
   -17840.0,
   0.21809256662),
  ('rar',
   4744.0,
   18072.0,
   4.809443507589,
   -18072.0,
   0.207924263675),
  ('ar',
   4880.0,
   17936.0,
   4.675409836066,
   -17936.0,
   0.213884992987),
  ('cpio',
   8192.0,
   14624.0,
   2.78515625,
   -14624.0,
   0.35904628331),
  ('tar',
   81920.0,
   -59104.0,
   0.278515625,
   59104.0,
   3.5904628331),
  ('7z',
   5152.0,
   17664.0,
   4.428571428571,
   -17664.0,
   0.225806451613),
  ('zip',
   4536.0,
   18280.0,
   5.029982363316,
   -18280.0,
   0.198807854137),
  ('zlib',
   3624.0,
   19192.0,
   6.295805739514,
   -19192.0,
   0.158835904628),
  ('gzip',
   3720.0,
   19096.0,
   6.133333333333,
   -19096.0,
   0.163043478261),
  ('xz',
   4800.0,
   18016.0,
   4.753333333333,
   -18016.0,
   0.210378681627),
  ('bzip2',
   4138.0,
   18678.0,
   5.51377477042,
   -18678.0,
   0.181363955119),
  ('lzx',
   3660.0,
   19156.0,
   6.233879781421,
   -19156.0,
   0.160413744741),
  ('lznt1',
   4176.0,
   18640.0,
   5.463601532567,
   -18640.0,
   0.183029453015),
  ('lzrw',
   4160.0,
   18656.0,
   5.484615384615,
   -18656.0,
   0.182328190743),
  ('lzjb',
   4176.0,
   18640.0,
   5.463601532567,
   -18640.0,
   0.183029453015),
  ('lzf',
   4024.0,
   18792.0,
   5.669980119284,
   -18792.0,
   0.176367461431),
  ('lzma',
   4779.0,
   18037.0,
   4.774220548232,
   -18037.0,
   0.209458274895),
  ('lzo',
   4104.0,
   18712.0,
   5.559454191033,
   -18712.0,
   0.179873772791),
  ('snappy',
   4016.0,
   18800.0,
   5.681274900398,
   -18800.0,
   0.176016830295),
  ('lz4',
   4136.0,
   18680.0,
   5.516441005803,
   -18680.0,
   0.181276297335),
  ('zstd',
   4051.0,
   18765.0,
   5.632189582819,
   -18765.0,
   0.177550841515),
  ('brotli',
   5945.0,
   16871.0,
   3.837846930193,
   -16871.0,
   0.260562762973),
  ('deflate',
   3810.0,
   19006.0,
   5.98845144357,
   -19006.0,
   0.166988078541),
  ('lzss',
   3752.0,
   19064.0,
   6.081023454158,
   -19064.0,
   0.164446002805),
  ('lzw',
   3804.0,
   19012.0,
   5.997896950578,
   -19012.0,
   0.166725105189),
  ('lz77',
   3752.0,
   19064.0,
   6.081023454158,
   -19064.0,
   0.164446002805),
  ('adaptive_huffman',
   4437.0,
   18379.0,
   5.142213207122,
   -18379.0,
   0.194468793829),
  ('elias_delta',
   4500.0,
   18316.0,
   5.070222222222,
   -18316.0,
   0.197230014025),
  ('elias_gamma',
   4734.0,
   18082.0,
   4.819602872835,
   -18082.0,
   0.207485974755),
  ('elias_omega',
   5120.0,
   17696.0,
   4.45625,
   -17696.0,
   0.224403927069),
  ('package_merge',
   3539.0,
   19277.0,
   6.447018931902,
   -19277.0,
   0.155110448808),
  ('golomb',
   3580.0,
   19236.0,
   6.373184357542,
   -19236.0,
   0.15690743338),
  ('huffman',
   3539.0,
   19277.0,
   6.447018931902,
   -19277.0,
   0.155110448808),
  ('shannon_length',
   3813.0,
   19003.0,
   5.983739837398,
   -19003.0,
   0.167119565217),
  ('fixed_length',
   4336.0,
   18480.0,
   5.261992619926,
   -18480.0,
   0.190042075736),
  ('byte_8n',
   4336.0,
   18480.0,
   5.261992619926,
   -18480.0,
   0.190042075736),
  ('arithmetic_ideal',
   3523.320978053132,
   19292.679021946868,
   6.475708611881,
   -19292.679021946868,
   0.154423254648),
  ('arithmetic_terminated',
   3525.320978053132,
   19290.679021946868,
   6.472034785496,
   -19290.679021946868,
   0.154510912432),
  ('adaptive_arithmetic',
   3760.590268250474,
   19055.409731749525,
   6.06713265006,
   -19055.409731749525,
   0.164822504744),
  ('tans',
   3537.0,
   19279.0,
   6.450664404863,
   -19279.0,
   0.155022791024),
  ('rans',
   3552.0,
   19264.0,
   6.423423423423,
   -19264.0,
   0.155680224404),
  ('dmc',
   4238.065533913512,
   18577.934466086488,
   5.383588294571,
   -18577.934466086488,
   0.185749716599),
  ('repair',
   3768.0,
   19048.0,
   6.055201698514,
   -19048.0,
   0.165147265077),
  ('ctw',
   3514.357041229868,
   19301.64295877013,
   6.492225955509,
   -19301.64295877013,
   0.154030375229),
  ('ppm',
   3540.125631334112,
   19275.87436866589,
   6.444969014109,
   -19275.87436866589,
   0.155159783982),
  ('bwt_mtf',
   3240.722493223945,
   19575.277506776056,
   7.040405356431,
   -19575.277506776056,
   0.142037276176),
  ('lz78',
   4581.0,
   18235.0,
   4.980571927527,
   -18235.0,
   0.200780154278)),
 ([(1, 0, 'literal', 1, 1, ('TOL', 9), 8, 8),
   (2,
    0,
    'literal',
    2,
    1,
    ('dataclass', 37),
    8,
    16),
   (3, 0, 'literal', 3, 1, ('Report', 8), 8, 24),
   (4, 0, 'literal', 4, 1, ('checks', 35), 8, 32),
   (5, 0, 'literal', 5, 1, ('list', 72), 8, 40),
   (6, 0, 'literal', 6, 1, ('dict', 43), 8, 48),
   (7, 0, 'literal', 7, 1, ('str', 115), 8, 56),
   (8, 0, 'literal', 8, 1, ('str', 115), 8, 64),
   (9, 0, 'literal', 9, 1, ('field', 56), 8, 72),
   (10,
    0,
    'literal',
    10,
    1,
    ('default_factory', 39),
    8,
    80)],
  [(533,
    0,
    'literal',
    533,
    1,
    ('failures', 55),
    8,
    4264),
   (534,
    0,
    'literal',
    534,
    1,
    ('report', 95),
    8,
    4272),
   (535,
    0,
    'literal',
    535,
    1,
    ('warnings', 129),
    8,
    4280),
   (536,
    0,
    'literal',
    536,
    1,
    ('report', 95),
    8,
    4288),
   (537,
    0,
    'literal',
    537,
    1,
    ('failed', 54),
    8,
    4296),
   (538,
    0,
    'literal',
    538,
    1,
    ('failed', 54),
    8,
    4304),
   (539,
    0,
    'literal',
    539,
    1,
    ('__name__', 13),
    8,
    4312),
   (540,
    0,
    'literal',
    540,
    1,
    ('exit', 53),
    8,
    4320),
   (541,
    0,
    'literal',
    541,
    1,
    ('sys', 120),
    8,
    4328),
   (542,
    0,
    'literal',
    542,
    1,
    ('main', 74),
    8,
    4336)]),
 ((1,
   1,
   504,
   504.0,
   504.0,
   0.0,
   0.0,
   0.0,
   0.0,
   0.0,
   0.0),
  (2,
   2,
   504,
   252.0,
   252.0,
   0.0,
   1.0,
   -252.0,
   0.5,
   -252.0,
   0.5),
  (4,
   4,
   504,
   126.0,
   126.0,
   0.0,
   1.0,
   -126.0,
   0.5,
   -126.0,
   0.5),
  (8,
   8,
   584,
   73.0,
   73.0,
   80.0,
   1.15873015873,
   -53.0,
   0.579365079365,
   -53.0,
   0.579365079365),
  (16,
   16,
   784,
   49.0,
   49.0,
   200.0,
   1.342465753425,
   -24.0,
   0.671232876712,
   -24.0,
   0.671232876712),
  (32,
   32,
   1280,
   40.0,
   40.0,
   496.0,
   1.632653061224,
   -9.0,
   0.816326530612,
   -9.0,
   0.816326530612),
  (64,
   64,
   2432,
   38.0,
   38.0,
   1152.0,
   1.9,
   -2.0,
   0.95,
   -2.0,
   0.95),
  (128,
   128,
   4416,
   34.5,
   34.5,
   1984.0,
   1.815789473684,
   -3.5,
   0.907894736842,
   -3.5,
   0.907894736842),
  (256,
   256,
   9696,
   37.875,
   37.875,
   5280.0,
   2.195652173913,
   3.375,
   1.097826086957,
   3.375,
   1.097826086957),
  (542,
   542,
   22816,
   42.09594095941,
   42.09594095941,
   13120.0,
   2.353135313531,
   4.22094095941,
   1.111443985727,
   4.22094095941,
   1.111443985727)))
EXPECTED_PRIMARY = 42.09594095941
EXPECTED_VARIANTS = ((('line_76',
   22704,
   41.889298892989,
   18368,
   4336,
   542,
   0,
   0,
   -0.206642066421,
   0.995091164095,
   True),
  ('line_72',
   22736,
   41.948339483395,
   18400,
   4336,
   542,
   0,
   0,
   -0.147601476015,
   0.99649368864,
   True),
  ('no_wrapping',
   22144,
   40.856088560886,
   17808,
   4336,
   542,
   0,
   0,
   -1.239852398524,
   0.970546984572,
   True),
  ('escape_boundary_60',
   22864,
   42.184501845018,
   18528,
   4336,
   542,
   0,
   0,
   0.088560885609,
   1.002103786816,
   True),
  ('minimal_decimal',
   19272,
   35.557195571956,
   14936,
   4336,
   542,
   0,
   0,
   -6.538745387454,
   0.844670406732,
   True),
  ('decimal_entity',
   27280,
   50.332103321033,
   22944,
   4336,
   542,
   0,
   0,
   8.236162361624,
   1.195652173913,
   True),
  ('binary_escape',
   45168,
   83.335793357934,
   40832,
   4336,
   542,
   0,
   0,
   41.239852398524,
   1.979663394109,
   True),
  ('hex_escape',
   18336,
   33.830258302583,
   14000,
   4336,
   542,
   0,
   0,
   -8.265682656827,
   0.803646563815,
   True),
  ('octal_escape',
   18336,
   33.830258302583,
   14000,
   4336,
   542,
   0,
   0,
   -8.265682656827,
   0.803646563815,
   True),
  ('shell_escape',
   40704,
   75.09963099631,
   36368,
   4336,
   542,
   0,
   0,
   33.0036900369,
   1.784011220196,
   True),
  ('regex_escape',
   31760,
   58.59778597786,
   27424,
   4336,
   542,
   0,
   0,
   16.50184501845,
   1.392005610098,
   True),
  ('js_escape',
   31760,
   58.59778597786,
   27424,
   4336,
   542,
   0,
   0,
   16.50184501845,
   1.392005610098,
   True),
  ('css_escape',
   31760,
   58.59778597786,
   27424,
   4336,
   542,
   0,
   0,
   16.50184501845,
   1.392005610098,
   True),
  ('html_entity',
   31760,
   58.59778597786,
   27424,
   4336,
   542,
   0,
   0,
   16.50184501845,
   1.392005610098,
   True),
  ('chr_printable',
   9248,
   17.062730627306,
   4912,
   4336,
   542,
   0,
   0,
   -25.033210332103,
   0.405329593268,
   True),
  ('checksum_double_sha256',
   22976,
   42.391143911439,
   18640,
   4336,
   542,
   0,
   0,
   0.29520295203,
   1.007012622721,
   True),
  ('lf',
   22456,
   41.431734317343,
   18120,
   4336,
   542,
   0,
   0,
   -0.664206642066,
   0.984221598878,
   True),
  ('longer_label',
   22896,
   42.243542435424,
   18560,
   4336,
   542,
   0,
   0,
   0.147601476015,
   1.00350631136,
   True),
  ('no_header_footer',
   22368,
   41.269372693727,
   18032,
   4336,
   542,
   0,
   0,
   -0.826568265683,
   0.980364656381,
   True),
  ('header_footer_excluded',
   22368,
   41.269372693727,
   18032,
   4336,
   542,
   0,
   0,
   -0.826568265683,
   0.980364656381,
   True),
  ('crlfs_excluded',
   22096,
   40.767527675277,
   17760,
   4336,
   542,
   0,
   0,
   -1.328413284133,
   0.968443197756,
   True),
  ('container_excluded',
   4336,
   8.0,
   0,
   4336,
   542,
   0,
   0,
   -34.09594095941,
   0.190042075736,
   True),
  ('data_8bit',
   22816,
   42.09594095941,
   18480,
   4336,
   542,
   0,
   0,
   0.0,
   1.0,
   True),
  ('data_utf8_newline',
   150112,
   276.959409594096,
   121088,
   29024,
   542,
   0,
   0,
   234.863468634686,
   6.579242636746,
   True),
  ('data_dictionary',
   61544,
   113.549815498155,
   57208,
   4336,
   542,
   0,
   0,
   71.453874538745,
   2.697405329593,
   True),
  ('reversed',
   22816,
   42.09594095941,
   18480,
   4336,
   542,
   0,
   0,
   0.0,
   1.0,
   True),
  ('hapax_merged',
   20056,
   37.0036900369,
   16262,
   3794,
   542,
   0,
   0,
   -5.092250922509,
   0.879032258065,
   True),
  ('hapax_removed',
   18928,
   37.041095890411,
   15351,
   3577,
   511,
   0,
   0,
   -5.054845068999,
   0.87992084382,
   True),
  ('dis_merged',
   20056,
   37.0036900369,
   16262,
   3794,
   542,
   0,
   0,
   -5.092250922509,
   0.879032258065,
   True),
  ('cap_2_overflow',
   22816,
   42.09594095941,
   18480,
   4336,
   542,
   0,
   0,
   0.0,
   1.0,
   True),
  ('cap_3_overflow',
   22816,
   42.09594095941,
   18480,
   4336,
   542,
   0,
   0,
   0.0,
   1.0,
   True),
  ('cap_5_overflow',
   22816,
   42.09594095941,
   18480,
   4336,
   542,
   0,
   0,
   0.0,
   1.0,
   True)),
 (('first_half',
   10272,
   37.90405904059,
   8375,
   1897,
   271,
   0,
   0,
   -4.191881918819,
   0.900420757363,
   True),
  ('second_half',
   10272,
   37.90405904059,
   8375,
   1897,
   271,
   0,
   0,
   -4.191881918819,
   0.900420757363,
   True),
  ('even_positions',
   10272,
   37.90405904059,
   8375,
   1897,
   271,
   0,
   0,
   -4.191881918819,
   0.900420757363,
   True),
  ('odd_positions',
   10272,
   37.90405904059,
   8375,
   1897,
   271,
   0,
   0,
   -4.191881918819,
   0.900420757363,
   True)),
 (('drop_one_hapax_type',
   22776,
   42.099815157116,
   18448,
   4328,
   541,
   0,
   0,
   0.003874197707,
   1.000092032572,
   True),
  ('duplicate_hapax',
   24088,
   42.038394415358,
   19504,
   4584,
   573,
   0,
   0,
   -0.057546544052,
   0.998632966915,
   True)))
EXPECTED_ENTROPY_COMP = [('decimal',
  42.09594095941,
  35.595348748979,
  6.475708611881,
  0.0,
  1.0,
  611.724119658011,
  0.0),
 ('binary',
  83.335793357934,
  76.835201147503,
  12.81972328986,
  41.239852398524,
  1.979663394109,
  1320.451897020683,
  708.727777362672),
 ('hex',
  33.830258302583,
  27.329666092153,
  5.204180974205,
  -8.265682656827,
  0.803646563815,
  469.674171439293,
  -142.049948218717),
 ('octal',
  33.830258302583,
  27.329666092153,
  5.204180974205,
  -8.265682656827,
  0.803646563815,
  469.674171439293,
  -142.049948218717),
 ('shell',
  75.09963099631,
  68.59903878588,
  11.552736822318,
  33.0036900369,
  1.784011220196,
  1178.909270045604,
  567.185150387593),
 ('regex',
  58.59778597786,
  52.09719376743,
  9.0142227171,
  16.50184501845,
  1.392005610098,
  895.316694851807,
  283.592575193797),
 ('js',
  58.59778597786,
  52.09719376743,
  9.0142227171,
  16.50184501845,
  1.392005610098,
  895.316694851807,
  283.592575193797),
 ('css',
  58.59778597786,
  52.09719376743,
  9.0142227171,
  16.50184501845,
  1.392005610098,
  895.316694851807,
  283.592575193797),
 ('hent',
  58.59778597786,
  52.09719376743,
  9.0142227171,
  16.50184501845,
  1.392005610098,
  895.316694851807,
  283.592575193797),
 ('uesc',
  50.332103321033,
  43.831511110603,
  7.742695079423,
  8.236162361624,
  1.195652173913,
  753.26674663309,
  141.542626975079),
 ('utf7',
  22.878228782288,
  16.377636571858,
  3.519406854283,
  -19.217712177122,
  0.54347826087,
  281.457990049493,
  -330.266129608518),
 ('puny',
  12.280442804428,
  5.779850593998,
  1.889126775977,
  -29.815498154982,
  0.291725105189,
  99.329663583352,
  -512.394456074659),
 ('pct',
  16.856088560886,
  10.355496350455,
  2.593008146833,
  -25.239852398524,
  0.400420757363,
  177.964456347284,
  -433.759663310726),
 ('qp',
  12.988929889299,
  6.488337678869,
  1.998114859206,
  -29.107011070111,
  0.308555399719,
  111.50537343067,
  -500.218746227341),
 ('base91',
  10.9963099631,
  4.495717752669,
  1.691585875123,
  -31.09963099631,
  0.261220196353,
  77.261189485087,
  -534.462930172924),
 ('z85',
  11.188191881919,
  4.687599671489,
  1.721103480998,
  -30.907749077491,
  0.265778401122,
  80.558777568735,
  -531.165342089276),
 ('base45',
  13.210332103321,
  6.709739892891,
  2.032173635215,
  -28.885608856089,
  0.31381486676,
  115.310282757957,
  -496.413836900054),
 ('base62',
  11.926199261993,
  5.425607051562,
  1.834632734362,
  -30.169741697417,
  0.283309957924,
  93.241808659692,
  -518.482310998319),
 ('base58',
  12.10332103321,
  5.60272882278,
  1.861879755169,
  -29.992619926199,
  0.287517531557,
  96.285736121522,
  -515.438383536489),
 ('base85',
  11.158671586716,
  4.658079376286,
  1.716562310863,
  -30.937269372694,
  0.26507713885,
  80.051456325097,
  -531.672663332914),
 ('base16',
  17.328413284133,
  10.827821073703,
  2.665666868986,
  -24.767527675277,
  0.411640953717,
  186.081596245497,
  -425.642523412514),
 ('base32',
  14.110701107011,
  7.610108896581,
  2.170679324319,
  -27.985239852399,
  0.335203366059,
  130.783580688925,
  -480.940538969086),
 ('base64',
  11.867158671587,
  5.366566461157,
  1.825550394093,
  -30.228782287823,
  0.28190743338,
  92.227166172416,
  -519.496953485595),
 ('yenc',
  9.357933579336,
  2.857341368906,
  1.439550932655,
  -32.738007380074,
  0.222300140252,
  49.104860463162,
  -562.619259194849),
 ('xxe',
  11.542435424354,
  5.041843213924,
  1.775597522613,
  -30.553505535055,
  0.274193548387,
  86.646632492395,
  -525.077487165616),
 ('uue',
  11.542435424354,
  5.041843213924,
  1.775597522613,
  -30.553505535055,
  0.274193548387,
  86.646632492395,
  -525.077487165616),
 ('hqx',
  12.39852398524,
  5.89793177481,
  1.907291456515,
  -29.69741697417,
  0.294530154278,
  101.358948557905,
  -510.365171100106),
 ('hog',
  8.354243542435,
  1.853651332005,
  1.28515114808,
  -33.741697416974,
  0.198457223001,
  31.855938179461,
  -579.86818147855),
 ('grp',
  8.472324723247,
  1.971732512817,
  1.303315828618,
  -33.623616236162,
  0.20126227209,
  33.885223154014,
  -577.838896503997),
 ('wad',
  8.413284132841,
  1.912691922411,
  1.294233488349,
  -33.682656826568,
  0.199859747546,
  32.870580666737,
  -578.853538991274),
 ('pak',
  9.121771217712,
  2.621179007282,
  1.403221571579,
  -32.974169741697,
  0.216690042076,
  45.046290514056,
  -566.677829143955),
 ('zoo',
  9.328413284133,
  2.827821073703,
  1.435009762521,
  -32.767527675277,
  0.22159887798,
  48.597539219524,
  -563.126580438487),
 ('arc',
  8.457564575646,
  1.956972365216,
  1.301045243551,
  -33.638376383764,
  0.200911640954,
  33.631562532195,
  -578.092557125816),
 ('lha',
  8.575645756458,
  2.075053546027,
  1.319209924089,
  -33.520295202952,
  0.203716690042,
  35.660847506748,
  -576.063272151263),
 ('arj',
  9.682656826568,
  3.182064616138,
  1.489503804135,
  -32.413284132841,
  0.230014025245,
  54.685394143183,
  -557.038725514828),
 ('cab',
  9.180811808118,
  2.680219597688,
  1.412303911848,
  -32.915129151292,
  0.21809256662,
  46.060933001333,
  -565.663186656678),
 ('rar',
  8.752767527675,
  2.252175317245,
  1.346456944897,
  -33.343173431734,
  0.207924263675,
  38.704774968578,
  -573.019344689433),
 ('ar',
  9.0036900369,
  2.50309782647,
  1.38505689104,
  -33.092250922509,
  0.213884992987,
  43.017005539503,
  -568.707114118508),
 ('cpio',
  15.114391143911,
  8.613798933481,
  2.325079108894,
  -26.981549815498,
  0.35904628331,
  148.032502972626,
  -463.691616685385),
 ('tar',
  151.143911439114,
  144.643319228684,
  23.250791088942,
  109.047970479705,
  3.5904628331,
  2485.768793657805,
  1874.044673999794),
 ('7z',
  9.505535055351,
  3.00494284492,
  1.462256783328,
  -32.590405904059,
  0.225806451613,
  51.641466681354,
  -560.082652976657),
 ('zip',
  8.369003690037,
  1.868411479607,
  1.287421733147,
  -33.726937269373,
  0.198807854137,
  32.10959880128,
  -579.614520856731),
 ('zlib',
  6.686346863469,
  0.185754653039,
  1.028575035478,
  -35.409594095941,
  0.158835904628,
  3.192287913898,
  -608.531831744113),
 ('gzip',
  6.863468634686,
  0.362876424256,
  1.055822056285,
  -35.232472324723,
  0.163043478261,
  6.236215375728,
  -605.487904282283),
 ('xz',
  8.856088560886,
  2.355496350455,
  1.362351040368,
  -33.239852398524,
  0.210378681627,
  40.480399321311,
  -571.243720336699),
 ('bzip2',
  7.634686346863,
  1.134094136433,
  1.17446012605,
  -34.461254612546,
  0.181363955119,
  19.489982865778,
  -592.234136792233),
 ('lzx',
  6.752767527675,
  0.252175317245,
  1.03879266828,
  -35.343173431734,
  0.160413744741,
  4.333760712084,
  -607.390358945927),
 ('lznt1',
  7.70479704797,
  1.20420483754,
  1.18524540512,
  -34.391143911439,
  0.183029453015,
  20.694870819419,
  -591.029248838592),
 ('lzrw',
  7.675276752768,
  1.174684542337,
  1.180704234985,
  -34.420664206642,
  0.182328190743,
  20.18754957578,
  -591.53657008223),
 ('lzjb',
  7.70479704797,
  1.20420483754,
  1.18524540512,
  -34.391143911439,
  0.183029453015,
  20.694870819419,
  -591.029248838592),
 ('lzf',
  7.424354243542,
  0.923762033112,
  1.142104288842,
  -34.671586715867,
  0.176367461431,
  15.875319004855,
  -595.848800653156),
 ('lzma',
  8.817343173432,
  2.316750963002,
  1.356390754566,
  -33.278597785978,
  0.209458274895,
  39.814540189036,
  -571.909579468975),
 ('lzo',
  7.571955719557,
  1.071363509127,
  1.164810139514,
  -34.523985239852,
  0.179873772791,
  18.411925223046,
  -593.312194434964),
 ('snappy',
  7.409594095941,
  0.909001885511,
  1.139833703774,
  -34.686346863469,
  0.176016830295,
  15.621658383036,
  -596.102461274975),
 ('lz4',
  7.630996309963,
  1.130404099533,
  1.173892479783,
  -34.464944649446,
  0.181276297335,
  19.426567710323,
  -592.297551947688),
 ('zstd',
  7.474169741697,
  0.973577531267,
  1.149767513444,
  -34.621771217712,
  0.177550841515,
  16.731423603495,
  -594.992696054516),
 ('brotli',
  10.968634686347,
  4.468042475917,
  1.687328528122,
  -31.127306273063,
  0.260562762973,
  76.785575819176,
  -534.938543838835),
 ('deflate',
  7.029520295203,
  0.528928084773,
  1.081366138292,
  -35.066420664207,
  0.166988078541,
  9.089897371193,
  -602.634222286818),
 ('lzss',
  6.922509225092,
  0.421917014662,
  1.064904396554,
  -35.173431734317,
  0.164446002805,
  7.250857863004,
  -604.473261795007),
 ('lzw',
  7.018450184502,
  0.517857974072,
  1.079663199491,
  -35.077490774908,
  0.166725105189,
  8.899651904829,
  -602.824467753182),
 ('lz77',
  6.922509225092,
  0.421917014662,
  1.064904396554,
  -35.173431734317,
  0.164446002805,
  7.250857863004,
  -604.473261795007),
 ('adaptive_huffman',
  8.186346863469,
  1.685754653039,
  1.25932324294,
  -33.909594095941,
  0.194468793829,
  28.970548606268,
  -582.753571051743),
 ('elias_delta',
  8.30258302583,
  1.8019908154,
  1.277204100345,
  -33.793357933579,
  0.197230014025,
  30.968126003094,
  -580.755993654917),
 ('elias_gamma',
  8.734317343173,
  2.233725132743,
  1.343618713563,
  -33.361623616236,
  0.207485974755,
  38.387699191304,
  -573.336420466707),
 ('elias_omega',
  9.446494464945,
  2.945902254515,
  1.453174443059,
  -32.649446494465,
  0.224403927069,
  50.626824194077,
  -561.097295463934),
 ('package_merge',
  6.529520295203,
  0.028928084773,
  1.004450069138,
  -35.566420664207,
  0.155110448808,
  0.49714380707,
  -611.226975850941),
 ('package_merge_l',
  10.0,
  3.49940778957,
  1.538321383082,
  -32.09594095941,
  0.23755259467,
  60.139097512295,
  -551.585022145716),
 ('golomb',
  6.605166051661,
  0.10457384123,
  1.016086817608,
  -35.490774907749,
  0.15690743338,
  1.797154493893,
  -609.926965164118),
 ('golomb_m',
  25.0,
  18.49940778957,
  3.845803457705,
  -17.09594095941,
  0.593881486676,
  317.921704435994,
  -293.802415222017),
 ('tans',
  6.525830258303,
  0.025238047872,
  1.003882422871,
  -35.570110701107,
  0.155022791024,
  0.433728651615,
  -611.290391006396),
 ('tans_e',
  3525.0,
  3518.49940778957,
  542.258287536353,
  3482.90405904059,
  83.737289621318,
  60467.19665329916,
  59855.47253364115),
 ('rans',
  6.553505535055,
  0.052913324625,
  1.008139769872,
  -35.542435424354,
  0.155680224404,
  0.909342317526,
  -610.814777340485),
 ('rans_e',
  440.0,
  433.49940778957,
  67.686140855602,
  397.90405904059,
  10.452314165498,
  7449.907162658341,
  6838.18304300033),
 ('dmc',
  7.819309103161,
  1.318716892731,
  1.202861039432,
  -34.276631856248,
  0.185749716599,
  22.662818560173,
  -589.061301097837),
 ('dmc_states',
  25.0,
  18.49940778957,
  3.845803457705,
  -17.09594095941,
  0.593881486676,
  317.921704435994,
  -293.802415222017),
 ('repair',
  6.952029520295,
  0.451437309865,
  1.069445566689,
  -35.143911439114,
  0.165147265077,
  7.758179106643,
  -603.965940551368),
 ('repair_g_over_n',
  0.869003690037,
  -5.631588520393,
  0.133680695836,
  -41.226937269373,
  0.020643408135,
  -96.78170466057,
  -708.505824318581),
 ('ctw',
  6.484053581605,
  -0.016538628825,
  0.997455827363,
  -35.611887377805,
  0.154030375229,
  -0.284224723567,
  -612.008344381578),
 ('ppm',
  6.531597105782,
  0.031004895352,
  1.00476954935,
  -35.564343853627,
  0.155159783982,
  0.532834850089,
  -611.191284807922),
 ('ppm_escapes_per_token',
  1.80442804428,
  -4.69616416615,
  0.277579024475,
  -40.291512915129,
  0.042864656381,
  -80.705962752782,
  -692.430082410793),
 ('bwt_mtf',
  5.979192791926,
  -0.521399418504,
  0.919792012539,
  -36.116748167484,
  0.142037276176,
  -8.960513423365,
  -620.684633081376),
 ('bwt_run_count_share',
  0.797421731123,
  -5.703170479307,
  0.122669090032,
  -41.298519228286,
  0.018942960127,
  -98.011876925732,
  -709.735996583743),
 ('lz78',
  8.452029520295,
  1.951437309865,
  1.300193774151,
  -33.643911439114,
  0.200780154278,
  33.536439799013,
  -578.187679858998),
 ('lz78_normalized_complexity',
  5.027019764587,
  -1.473572445843,
  0.773317199704,
  -37.068921194823,
  0.119418158854,
  -25.324089772025,
  -637.048209430036),
 ('huffman',
  6.529520295203,
  0.028928084773,
  1.004450069138,
  -35.566420664207,
  0.155110448808,
  0.49714380707,
  -611.226975850941),
 ('shannon_length',
  7.035055350554,
  0.534463140123,
  1.082217607692,
  -35.060885608856,
  0.167119565217,
  9.185020104375,
  -602.539099553636),
 ('fixed_length',
  8.0,
  1.49940778957,
  1.230657106465,
  -34.09594095941,
  0.190042075736,
  25.768083255801,
  -585.95603640221),
 ('arithmetic_ideal',
  6.50059221043,
  0.0,
  1.0,
  -35.595348748979,
  0.154423254648,
  0.0,
  -611.724119658011),
 ('arithmetic_terminated',
  6.504282247331,
  0.0036900369,
  1.000567646267,
  -35.591658712079,
  0.154510912432,
  0.063415155455,
  -611.660704502556),
 ('adaptive_arithmetic_alpha_0p5',
  6.938358428506,
  0.437766218076,
  1.067342513406,
  -35.157582530903,
  0.164822504744,
  7.523234461255,
  -604.200885196756),
 ('simple_good_turing',
  6.192807988679,
  -0.307784221751,
  0.952652895031,
  -35.90313297073,
  0.147111760601,
  -5.289427936862,
  -617.013547594873),
 ('simple_good_turing_full',
  6.712266697687,
  0.211674487256,
  1.032562339,
  -35.383674261723,
  0.159451637016,
  3.637733409614,
  -608.086386248397),
 ('stupid_backoff',
  6.361782774289,
  -0.138809436141,
  0.978646647621,
  -35.734158185121,
  0.151125800476,
  -2.385510554271,
  -614.109630212282),
 ('katz_backoff',
  6.668126366367,
  0.167534155937,
  1.025772137447,
  -35.427814593042,
  0.158403071992,
  2.879159431084,
  -608.844960226927),
 ('jelinek_mercer',
  6.600668950182,
  0.100076739752,
  1.015395018871,
  -35.495272009227,
  0.156800603568,
  1.719869524384,
  -610.004250133626),
 ('kneser_ney',
  6.50059221043,
  0.0,
  1.0,
  -35.595348748979,
  0.154423254648,
  0.0,
  -611.724119658011),
 ('modified_kneser_ney',
  6.647489784364,
  0.146897573934,
  1.022597567911,
  -35.448451175046,
  0.157912844632,
  2.524509303961,
  -609.19961035405),
 ('witten_bell',
  6.224803312087,
  -0.275788898344,
  0.957574804046,
  -35.871137647323,
  0.14787181781,
  -4.739572078375,
  -616.463691736386),
 ('witten_bell_full',
  6.72049987612,
  0.21990766569,
  1.033828866444,
  -35.375441083289,
  0.159647218305,
  3.779224756278,
  -607.944894901733),
 ('perks',
  6.341449803404,
  -0.159142407026,
  0.975518783232,
  -35.754491156006,
  0.150642785477,
  -2.734942970353,
  -614.459062628364),
 ('laplace',
  6.552361689008,
  0.051769478578,
  1.007963809589,
  -35.543579270402,
  0.155653052044,
  0.889684743125,
  -610.834434914885),
 ('jeffreys',
  6.462208498802,
  -0.038383711628,
  0.994095351564,
  -35.633732460607,
  0.153511439619,
  -0.659643549787,
  -612.383763207798),
 ('wolpert_wolf',
  6.351530686462,
  -0.149061523968,
  0.977069547029,
  -35.744410272948,
  0.15088225947,
  -2.561697882701,
  -614.285817540711),
 ('nsb',
  6.663647705073,
  0.163055494643,
  1.025083175404,
  -35.432293254337,
  0.158296680231,
  2.802191365484,
  -608.921928292527),
 ('miller_madow',
  6.674940042862,
  0.174347832432,
  1.026820299872,
  -35.421000916547,
  0.158564932645,
  2.996255917057,
  -608.727863740954),
 ('panzeri_treves',
  6.688559773433,
  0.187967563003,
  1.028915452149,
  -35.407381185976,
  0.158888472879,
  3.230317893872,
  -608.493801764139),
 ('grassberger',
  6.467956936792,
  -0.032635273638,
  0.994979646072,
  -35.627984022617,
  0.153647995255,
  -0.560853727734,
  -612.284973385745),
 ('hausser_strimmer',
  6.707881404605,
  0.207289194175,
  1.031887739988,
  -35.388059554804,
  0.159347463241,
  3.562369924105,
  -608.161749733906),
 ('chao_shen',
  6.751391745788,
  0.250799535357,
  1.038581028811,
  -35.344549213622,
  0.160381062685,
  4.310117202646,
  -607.414002455364),
 ('basharin_sd',
  0.058188565082,
  -6.442403645348,
  0.008951271392,
  -42.037752394328,
  0.001382284462,
  -110.715973770172,
  -722.440093428182),
 ('jackknife_entropy',
  6.733235890433,
  0.232643680003,
  1.035788074759,
  -35.362705068977,
  0.15994976563,
  3.998099621029,
  -607.726020036982),
 ('simpson',
  0.015754142781,
  -6.484838067649,
  0.002423493471,
  -42.080186816628,
  0.000374243749,
  -111.445230837104,
  -723.169350495115),
 ('gini_simpson',
  0.984245857219,
  -5.516346353211,
  0.151408644837,
  -41.111695102191,
  0.023381015718,
  -94.801209574992,
  -706.525329233003),
 ('renyi_2',
  5.9881249336,
  -0.51246727683,
  0.921166062992,
  -36.107816025809,
  0.142249461519,
  -8.807010038953,
  -620.531129696964),
 ('berger_parker',
  0.049815498155,
  -6.450776712275,
  0.007663224602,
  -42.046125461255,
  0.001183380084,
  -110.859869171532,
  -722.583988829543)]
EXPECTED_RICHNESS_COMP = [('chao1',
  147.015625,
  56.46879615939,
  1.623641897595,
  -4700466095586.8125,
  3.1e-11),
 ('chao1_bc',
  146.090909090909,
  55.544080250299,
  1.613429326698,
  -4700466095587.737,
  3.1e-11),
 ('zelterman',
  151.181910819505,
  60.635081978895,
  1.669654396021,
  -4700466095582.646,
  3.2e-11),
 ('chao_bunge10',
  155.809547908232,
  65.262719067622,
  1.720762062054,
  -4700466095578.019,
  3.3e-11),
 ('chao_lee',
  171.276839348301,
  80.730010507691,
  1.891582969182,
  -4700466095562.552,
  3.6e-11),
 ('efron_thisted10',
  157.0,
  66.45317115939,
  1.733909425767,
  -4700466095576.828,
  3.3e-11),
 ('good_toulmin10',
  157.0,
  66.45317115939,
  1.733909425767,
  -4700466095576.828,
  3.3e-11),
 ('jackknife1',
  162.942804428044,
  72.395975587434,
  1.799541811838,
  -4700466095570.886,
  3.5e-11),
 ('jackknife2',
  162.005425923021,
  71.458597082411,
  1.789189395116,
  -4700466095571.822,
  3.4e-11),
 ('bootstrap',
  148.900186709126,
  58.353357868516,
  1.644455014225,
  -4700466095584.928,
  3.2e-11),
 ('good_turing_v_over_c',
  140.00782778865,
  49.46099894804,
  1.546247721553,
  -4700466095593.82,
  3e-11),
 ('margalef',
  20.809287482061,
  -69.737541358549,
  0.229817959928,
  -4700466095713.019,
  4e-12),
 ('menhinick',
  5.669885490556,
  -84.876943350054,
  0.062618266848,
  -4700466095728.158,
  1e-12),
 ('ttr',
  0.243542435424,
  -90.303286405186,
  0.002689684869,
  -4700466095733.585,
  0.0)]
EXPECTED_SHARES = (
    (0.234848484848,
 0.242424242424,
 0.765151515152,
 0.057195571956,
 0.118081180812))
EXPECTED_SPECTRUM = [(1,
  31,
  0.234848484848,
  0.057195571956,
  0.234848484848,
  0.057195571956,
  0.079909443969,
  0.079909443969,
  0.057195571956,
  0.057195571956,
  42.09594095941,
  287.354838709677),
 (2,
  32,
  0.242424242424,
  0.118081180812,
  0.477272727273,
  0.175276752768,
  0.146809655399,
  0.226719099368,
  0.118081180812,
  0.175276752768,
  42.09594095941,
  189.4375),
 (3,
  19,
  0.143939393939,
  0.105166051661,
  0.621212121212,
  0.280442804428,
  0.121288873616,
  0.348007972984,
  0.105166051661,
  0.280442804428,
  42.09594095941,
  213.736842105263),
 (4,
  8,
  0.060606060606,
  0.059040590406,
  0.681818181818,
  0.339483394834,
  0.06432248743,
  0.412330460414,
  0.059040590406,
  0.339483394834,
  42.09594095941,
  246.75),
 (5,
  13,
  0.098484848485,
  0.119926199262,
  0.780303030303,
  0.459409594096,
  0.124715960952,
  0.537046421366,
  0.119926199262,
  0.459409594096,
  42.09594095941,
  302.923076923077),
 (6,
  7,
  0.05303030303,
  0.077490774908,
  0.833333333333,
  0.536900369004,
  0.077450177377,
  0.614496598743,
  0.077490774908,
  0.536900369004,
  42.09594095941,
  89.714285714286),
 (7,
  6,
  0.045454545455,
  0.077490774908,
  0.878787878788,
  0.614391143911,
  0.074799132595,
  0.689295731338,
  0.077490774908,
  0.614391143911,
  42.09594095941,
  237.5),
 (8,
  3,
  0.022727272727,
  0.044280442804,
  0.901515151515,
  0.658671586716,
  0.041430110371,
  0.730725841709,
  0.044280442804,
  0.658671586716,
  42.09594095941,
  184.666666666667),
 (9,
  6,
  0.045454545455,
  0.09963099631,
  0.94696969697,
  0.758302583026,
  0.090613401431,
  0.82133924314,
  0.09963099631,
  0.758302583026,
  42.09594095941,
  203.333333333333),
 (10,
  0,
  0.0,
  0.0,
  0.94696969697,
  0.758302583026,
  0.0,
  0.82133924314,
  0.0,
  0.758302583026,
  0.0,
  0.0),
 ('gt10',
  7,
  0.05303030303,
  0.241697416974,
  1.0,
  1.0,
  0.17866075686,
  1.0,
  0.241697416974,
  1.0,
  42.09594095941,
  76.857142857143)]
EXPECTED_ELIGIBLE = (69,
 (0.005484873832,
  0.005372361416,
  -0.010279879335,
  0.047748360979),
 (0.003874197707,
  0.003874197707,
  0.003874197707,
  0.003874197707),
 [(0, []),
  (13,
   ['caps',
    'close',
    'default',
    'dict',
    'doc_seeds',
    'efforts',
    'elem',
    'get',
    'print',
    'sdf',
    'sdf_seeds',
    'tag',
    'type']),
  (13,
   ['add_argument',
    'book',
    'bounds',
    'c',
    'checks',
    'doc',
    'exc',
    'overrides',
    'read_text',
    'seeds_match',
    'self',
    'suction',
    'torque']),
  (9,
   ['ParseError',
    'Path',
    'args',
    'belt_default',
    'list',
    'parser',
    'root',
    'search_one',
    'seed_default']),
  (34,
   ['Report',
    'TOL',
    'add',
    'all',
    'book_seeds',
    'check',
    'defaults',
    'failed',
    'failures',
    'float',
    'floats',
    'group',
    'help',
    'high',
    'int',
    'json',
    'low',
    'match',
    'object',
    'path',
    'plugin',
    're',
    'readme',
    'report',
    'run_sh',
    'runbook',
    'sorted',
    'str',
    'text',
    'track_bounds',
    'value',
    'values',
    'warnings',
    'world']),
  (0, [])],
 [('report',
   27,
   4.32726153919,
   1136.590405904059,
   0.047748360979,
   0.003874197707),
  ('float',
   22,
   4.622717422717,
   926.110701107011,
   0.027135963667,
   0.003874197707),
  ('str',
   21,
   4.689831618575,
   884.014760147601,
   0.023060959976,
   0.003874197707),
  ('text',
   19,
   4.83422152791,
   799.822878228782,
   0.014957702158,
   0.003874197707),
  ('add',
   17,
   4.994686200104,
   715.630996309963,
   0.037392373924,
   0.003874197707),
  ('int',
   14,
   5.274794119296,
   589.343173431734,
   0.025271161803,
   0.003874197707),
  ('group',
   11,
   5.622717422717,
   463.055350553506,
   0.01328691253,
   0.003874197707),
  ('ParseError',
   9,
   5.912224039912,
   378.863468634686,
   0.005372361416,
   0.003874197707),
  ('Path',
   9,
   5.912224039912,
   378.863468634686,
   0.005372361416,
   0.003874197707),
  ('args',
   9,
   5.912224039912,
   378.863468634686,
   0.005372361416,
   0.003874197707)],
 [('Report',
   3,
   7.497186540633,
   126.287822878229,
   0.011665719626,
   0.003874197707),
  ('all',
   3,
   7.497186540633,
   126.287822878229,
   0.011665719626,
   0.003874197707),
  ('book_seeds',
   3,
   7.497186540633,
   126.287822878229,
   0.011665719626,
   0.003874197707),
  ('defaults',
   3,
   7.497186540633,
   126.287822878229,
   0.011665719626,
   0.003874197707),
  ('help',
   3,
   7.497186540633,
   126.287822878229,
   0.011665719626,
   0.003874197707),
  ('high',
   3,
   7.497186540633,
   126.287822878229,
   0.011665719626,
   0.003874197707),
  ('low',
   3,
   7.497186540633,
   126.287822878229,
   0.011665719626,
   0.003874197707),
  ('match',
   3,
   7.497186540633,
   126.287822878229,
   0.011665719626,
   0.003874197707),
  ('object',
   3,
   7.497186540633,
   126.287822878229,
   0.011665719626,
   0.003874197707),
  ('path',
   3,
   7.497186540633,
   126.287822878229,
   0.011665719626,
   0.003874197707)],
 [('ParseError',
   9,
   0.016605166052,
   5.912224039912,
   0.068048658334,
   0.015102233572,
   9,
   0,
   378.863468634686,
   0.016605166052,
   6.501528263776,
   42.099815157116,
   0.000936053346,
   1.000143995088,
   0.003874197707,
   1.000092032572,
   6.486369814039,
   42.101313320826,
   -0.014222396391,
   0.997812138351,
   0.005372361416,
   1.000127621839),
  ('Path',
   9,
   0.016605166052,
   5.912224039912,
   0.068048658334,
   0.015102233572,
   9,
   0,
   378.863468634686,
   0.016605166052,
   6.501528263776,
   42.099815157116,
   0.000936053346,
   1.000143995088,
   0.003874197707,
   1.000092032572,
   6.486369814039,
   42.101313320826,
   -0.014222396391,
   0.997812138351,
   0.005372361416,
   1.000127621839),
  ('Report',
   3,
   0.005535055351,
   7.497186540633,
   0.028763765938,
   0.006383624927,
   3,
   0,
   126.287822878229,
   0.005535055351,
   6.498248342314,
   42.099815157116,
   -0.002343868116,
   0.999639437756,
   0.003874197707,
   1.000092032572,
   6.487037724611,
   42.107606679035,
   -0.01355448582,
   0.997914884463,
   0.011665719626,
   1.000277122197),
  ('TOL',
   4,
   0.007380073801,
   7.082149041354,
   0.036228572991,
   0.008040310929,
   4,
   0,
   168.383763837638,
   0.007380073801,
   6.499154488332,
   42.099815157116,
   -0.001437722098,
   0.999778832135,
   0.003874197707,
   1.000092032572,
   6.485581689024,
   42.111524163569,
   -0.015010521406,
   0.997690899395,
   0.015583204159,
   1.000370183058),
  ('add',
   17,
   0.031365313653,
   4.994686200104,
   0.108588367483,
   0.024099327291,
   17,
   0,
   715.630996309963,
   0.031365313653,
   6.503298214401,
   42.099815157116,
   0.002706003971,
   1.000416270377,
   0.003874197707,
   1.000092032572,
   6.50337945244,
   42.133333333333,
   0.00278724201,
   1.000428767398,
   0.037392373924,
   1.000888265545),
  ('add_argument',
   7,
   0.012915129151,
   6.274794119296,
   0.056172492558,
   0.012466522099,
   7,
   0,
   294.671586715867,
   0.012915129151,
   6.500811783992,
   42.099815157116,
   0.000219573562,
   1.000033777471,
   0.003874197707,
   1.000092032572,
   6.484792617912,
   42.093457943925,
   -0.015799592518,
   0.997569514899,
   -0.002483015484,
   0.999941015323),
  ('all',
   3,
   0.005535055351,
   7.497186540633,
   0.028763765938,
   0.006383624927,
   3,
   0,
   126.287822878229,
   0.005535055351,
   6.498248342314,
   42.099815157116,
   -0.002343868116,
   0.999639437756,
   0.003874197707,
   1.000092032572,
   6.487037724611,
   42.107606679035,
   -0.01355448582,
   0.997914884463,
   0.011665719626,
   1.000277122197),
  ('args',
   9,
   0.016605166052,
   5.912224039912,
   0.068048658334,
   0.015102233572,
   9,
   0,
   378.863468634686,
   0.016605166052,
   6.501528263776,
   42.099815157116,
   0.000936053346,
   1.000143995088,
   0.003874197707,
   1.000092032572,
   6.486369814039,
   42.101313320826,
   -0.014222396391,
   0.997812138351,
   0.005372361416,
   1.000127621839),
  ('belt_default',
   8,
   0.014760147601,
   6.082149041354,
   0.062226191288,
   0.01381003679,
   8,
   0,
   336.767527675277,
   0.014760147601,
   6.501194050342,
   42.099815157116,
   0.000601839912,
   1.000092582321,
   0.003874197707,
   1.000092032572,
   6.485407912286,
   42.097378277154,
   -0.015184298145,
   0.997664166948,
   0.001437317744,
   1.000034143856),
  ('book',
   7,
   0.012915129151,
   6.274794119296,
   0.056172492558,
   0.012466522099,
   7,
   0,
   294.671586715867,
   0.012915129151,
   6.500811783992,
   42.099815157116,
   0.000219573562,
   1.000033777471,
   0.003874197707,
   1.000092032572,
   6.484792617912,
   42.093457943925,
   -0.015799592518,
   0.997569514899,
   -0.002483015484,
   0.999941015323),
  ('book_seeds',
   3,
   0.005535055351,
   7.497186540633,
   0.028763765938,
   0.006383624927,
   3,
   0,
   126.287822878229,
   0.005535055351,
   6.498248342314,
   42.099815157116,
   -0.002343868116,
   0.999639437756,
   0.003874197707,
   1.000092032572,
   6.487037724611,
   42.107606679035,
   -0.01355448582,
   0.997914884463,
   0.011665719626,
   1.000277122197),
  ('bounds',
   6,
   0.011070110701,
   6.497186540633,
   0.049854315855,
   0.011064311054,
   6,
   0,
   252.575645756458,
   0.011070110701,
   6.500365249944,
   42.099815157116,
   -0.000226960486,
   0.999965086183,
   0.003874197707,
   1.000092032572,
   6.484570482703,
   42.089552238806,
   -0.016021727727,
   0.997535343364,
   -0.006388720604,
   0.999848234284),
  ('c',
   6,
   0.011070110701,
   6.497186540633,
   0.049854315855,
   0.011064311054,
   6,
   0,
   252.575645756458,
   0.011070110701,
   6.500365249944,
   42.099815157116,
   -0.000226960486,
   0.999965086183,
   0.003874197707,
   1.000092032572,
   6.484570482703,
   42.089552238806,
   -0.016021727727,
   0.997535343364,
   -0.006388720604,
   0.999848234284),
  ('caps',
   5,
   0.009225092251,
   6.760220946467,
   0.043227196393,
   0.009593535458,
   5,
   0,
   210.479704797048,
   0.009225092251,
   6.499828292355,
   42.099815157116,
   -0.000763918075,
   0.999882484849,
   0.003874197707,
   1.000092032572,
   6.484804047285,
   42.085661080074,
   -0.015788163145,
   0.997571273103,
   -0.010279879335,
   0.999755798799),
  ('check',
   4,
   0.007380073801,
   7.082149041354,
   0.036228572991,
   0.008040310929,
   4,
   0,
   168.383763837638,
   0.007380073801,
   6.499154488332,
   42.099815157116,
   -0.001437722098,
   0.999778832135,
   0.003874197707,
   1.000092032572,
   6.485581689024,
   42.111524163569,
   -0.015010521406,
   0.997690899395,
   0.015583204159,
   1.000370183058),
  ('checks',
   6,
   0.011070110701,
   6.497186540633,
   0.049854315855,
   0.011064311054,
   6,
   0,
   252.575645756458,
   0.011070110701,
   6.500365249944,
   42.099815157116,
   -0.000226960486,
   0.999965086183,
   0.003874197707,
   1.000092032572,
   6.484570482703,
   42.089552238806,
   -0.016021727727,
   0.997535343364,
   -0.006388720604,
   0.999848234284),
  ('close',
   5,
   0.009225092251,
   6.760220946467,
   0.043227196393,
   0.009593535458,
   5,
   0,
   210.479704797048,
   0.009225092251,
   6.499828292355,
   42.099815157116,
   -0.000763918075,
   0.999882484849,
   0.003874197707,
   1.000092032572,
   6.484804047285,
   42.085661080074,
   -0.015788163145,
   0.997571273103,
   -0.010279879335,
   0.999755798799),
  ('default',
   5,
   0.009225092251,
   6.760220946467,
   0.043227196393,
   0.009593535458,
   5,
   0,
   210.479704797048,
   0.009225092251,
   6.499828292355,
   42.099815157116,
   -0.000763918075,
   0.999882484849,
   0.003874197707,
   1.000092032572,
   6.484804047285,
   42.085661080074,
   -0.015788163145,
   0.997571273103,
   -0.010279879335,
   0.999755798799),
  ('defaults',
   3,
   0.005535055351,
   7.497186540633,
   0.028763765938,
   0.006383624927,
   3,
   0,
   126.287822878229,
   0.005535055351,
   6.498248342314,
   42.099815157116,
   -0.002343868116,
   0.999639437756,
   0.003874197707,
   1.000092032572,
   6.487037724611,
   42.107606679035,
   -0.01355448582,
   0.997914884463,
   0.011665719626,
   1.000277122197),
  ('dict',
   5,
   0.009225092251,
   6.760220946467,
   0.043227196393,
   0.009593535458,
   5,
   0,
   210.479704797048,
   0.009225092251,
   6.499828292355,
   42.099815157116,
   -0.000763918075,
   0.999882484849,
   0.003874197707,
   1.000092032572,
   6.484804047285,
   42.085661080074,
   -0.015788163145,
   0.997571273103,
   -0.010279879335,
   0.999755798799),
  ('doc',
   7,
   0.012915129151,
   6.274794119296,
   0.056172492558,
   0.012466522099,
   7,
   0,
   294.671586715867,
   0.012915129151,
   6.500811783992,
   42.099815157116,
   0.000219573562,
   1.000033777471,
   0.003874197707,
   1.000092032572,
   6.484792617912,
   42.093457943925,
   -0.015799592518,
   0.997569514899,
   -0.002483015484,
   0.999941015323),
  ('doc_seeds',
   5,
   0.009225092251,
   6.760220946467,
   0.043227196393,
   0.009593535458,
   5,
   0,
   210.479704797048,
   0.009225092251,
   6.499828292355,
   42.099815157116,
   -0.000763918075,
   0.999882484849,
   0.003874197707,
   1.000092032572,
   6.484804047285,
   42.085661080074,
   -0.015788163145,
   0.997571273103,
   -0.010279879335,
   0.999755798799),
  ('efforts',
   5,
   0.009225092251,
   6.760220946467,
   0.043227196393,
   0.009593535458,
   5,
   0,
   210.479704797048,
   0.009225092251,
   6.499828292355,
   42.099815157116,
   -0.000763918075,
   0.999882484849,
   0.003874197707,
   1.000092032572,
   6.484804047285,
   42.085661080074,
   -0.015788163145,
   0.997571273103,
   -0.010279879335,
   0.999755798799),
  ('elem',
   5,
   0.009225092251,
   6.760220946467,
   0.043227196393,
   0.009593535458,
   5,
   0,
   210.479704797048,
   0.009225092251,
   6.499828292355,
   42.099815157116,
   -0.000763918075,
   0.999882484849,
   0.003874197707,
   1.000092032572,
   6.484804047285,
   42.085661080074,
   -0.015788163145,
   0.997571273103,
   -0.010279879335,
   0.999755798799),
  ('exc',
   7,
   0.012915129151,
   6.274794119296,
   0.056172492558,
   0.012466522099,
   7,
   0,
   294.671586715867,
   0.012915129151,
   6.500811783992,
   42.099815157116,
   0.000219573562,
   1.000033777471,
   0.003874197707,
   1.000092032572,
   6.484792617912,
   42.093457943925,
   -0.015799592518,
   0.997569514899,
   -0.002483015484,
   0.999941015323),
  ('failed',
   4,
   0.007380073801,
   7.082149041354,
   0.036228572991,
   0.008040310929,
   4,
   0,
   168.383763837638,
   0.007380073801,
   6.499154488332,
   42.099815157116,
   -0.001437722098,
   0.999778832135,
   0.003874197707,
   1.000092032572,
   6.485581689024,
   42.111524163569,
   -0.015010521406,
   0.997690899395,
   0.015583204159,
   1.000370183058),
  ('failures',
   4,
   0.007380073801,
   7.082149041354,
   0.036228572991,
   0.008040310929,
   4,
   0,
   168.383763837638,
   0.007380073801,
   6.499154488332,
   42.099815157116,
   -0.001437722098,
   0.999778832135,
   0.003874197707,
   1.000092032572,
   6.485581689024,
   42.111524163569,
   -0.015010521406,
   0.997690899395,
   0.015583204159,
   1.000370183058),
  ('float',
   22,
   0.040590405904,
   4.622717422717,
   0.130060734424,
   0.028864751163,
   22,
   0,
   926.110701107011,
   0.040590405904,
   6.504004242923,
   42.099815157116,
   0.003412032493,
   1.000524880254,
   0.003874197707,
   1.000092032572,
   6.520259530816,
   42.123076923077,
   0.019667320386,
   1.00302546595,
   0.027135963667,
   1.000644621858),
  ('floats',
   4,
   0.007380073801,
   7.082149041354,
   0.036228572991,
   0.008040310929,
   4,
   0,
   168.383763837638,
   0.007380073801,
   6.499154488332,
   42.099815157116,
   -0.001437722098,
   0.999778832135,
   0.003874197707,
   1.000092032572,
   6.485581689024,
   42.111524163569,
   -0.015010521406,
   0.997690899395,
   0.015583204159,
   1.000370183058),
  ('get',
   5,
   0.009225092251,
   6.760220946467,
   0.043227196393,
   0.009593535458,
   5,
   0,
   210.479704797048,
   0.009225092251,
   6.499828292355,
   42.099815157116,
   -0.000763918075,
   0.999882484849,
   0.003874197707,
   1.000092032572,
   6.484804047285,
   42.085661080074,
   -0.015788163145,
   0.997571273103,
   -0.010279879335,
   0.999755798799),
  ('group',
   11,
   0.020295202952,
   5.622717422717,
   0.079097929917,
   0.017554430049,
   11,
   0,
   463.055350553506,
   0.020295202952,
   6.502092296757,
   42.099815157116,
   0.001500086327,
   1.000230761487,
   0.003874197707,
   1.000092032572,
   6.489196949946,
   42.10922787194,
   -0.011395260484,
   0.998247042713,
   0.01328691253,
   1.000315634055),
  ('help',
   3,
   0.005535055351,
   7.497186540633,
   0.028763765938,
   0.006383624927,
   3,
   0,
   126.287822878229,
   0.005535055351,
   6.498248342314,
   42.099815157116,
   -0.002343868116,
   0.999639437756,
   0.003874197707,
   1.000092032572,
   6.487037724611,
   42.107606679035,
   -0.01355448582,
   0.997914884463,
   0.011665719626,
   1.000277122197),
  ('high',
   3,
   0.005535055351,
   7.497186540633,
   0.028763765938,
   0.006383624927,
   3,
   0,
   126.287822878229,
   0.005535055351,
   6.498248342314,
   42.099815157116,
   -0.002343868116,
   0.999639437756,
   0.003874197707,
   1.000092032572,
   6.487037724611,
   42.107606679035,
   -0.01355448582,
   0.997914884463,
   0.011665719626,
   1.000277122197),
  ('int',
   14,
   0.025830258303,
   5.274794119296,
   0.094440814401,
   0.02095952033,
   14,
   0,
   589.343173431734,
   0.025830258303,
   6.502762880338,
   42.099815157116,
   0.002170669907,
   1.000333918793,
   0.003874197707,
   1.000092032572,
   6.495339510548,
   42.121212121212,
   -0.005252699882,
   0.999191965945,
   0.025271161803,
   1.000600323006),
  ('json',
   4,
   0.007380073801,
   7.082149041354,
   0.036228572991,
   0.008040310929,
   4,
   0,
   168.383763837638,
   0.007380073801,
   6.499154488332,
   42.099815157116,
   -0.001437722098,
   0.999778832135,
   0.003874197707,
   1.000092032572,
   6.485581689024,
   42.111524163569,
   -0.015010521406,
   0.997690899395,
   0.015583204159,
   1.000370183058),
  ('list',
   8,
   0.014760147601,
   6.082149041354,
   0.062226191288,
   0.01381003679,
   8,
   0,
   336.767527675277,
   0.014760147601,
   6.501194050342,
   42.099815157116,
   0.000601839912,
   1.000092582321,
   0.003874197707,
   1.000092032572,
   6.485407912286,
   42.097378277154,
   -0.015184298145,
   0.997664166948,
   0.001437317744,
   1.000034143856),
  ('low',
   3,
   0.005535055351,
   7.497186540633,
   0.028763765938,
   0.006383624927,
   3,
   0,
   126.287822878229,
   0.005535055351,
   6.498248342314,
   42.099815157116,
   -0.002343868116,
   0.999639437756,
   0.003874197707,
   1.000092032572,
   6.487037724611,
   42.107606679035,
   -0.01355448582,
   0.997914884463,
   0.011665719626,
   1.000277122197),
  ('match',
   3,
   0.005535055351,
   7.497186540633,
   0.028763765938,
   0.006383624927,
   3,
   0,
   126.287822878229,
   0.005535055351,
   6.498248342314,
   42.099815157116,
   -0.002343868116,
   0.999639437756,
   0.003874197707,
   1.000092032572,
   6.487037724611,
   42.107606679035,
   -0.01355448582,
   0.997914884463,
   0.011665719626,
   1.000277122197),
  ('object',
   3,
   0.005535055351,
   7.497186540633,
   0.028763765938,
   0.006383624927,
   3,
   0,
   126.287822878229,
   0.005535055351,
   6.498248342314,
   42.099815157116,
   -0.002343868116,
   0.999639437756,
   0.003874197707,
   1.000092032572,
   6.487037724611,
   42.107606679035,
   -0.01355448582,
   0.997914884463,
   0.011665719626,
   1.000277122197),
  ('overrides',
   7,
   0.012915129151,
   6.274794119296,
   0.056172492558,
   0.012466522099,
   7,
   0,
   294.671586715867,
   0.012915129151,
   6.500811783992,
   42.099815157116,
   0.000219573562,
   1.000033777471,
   0.003874197707,
   1.000092032572,
   6.484792617912,
   42.093457943925,
   -0.015799592518,
   0.997569514899,
   -0.002483015484,
   0.999941015323),
  ('parser',
   9,
   0.016605166052,
   5.912224039912,
   0.068048658334,
   0.015102233572,
   9,
   0,
   378.863468634686,
   0.016605166052,
   6.501528263776,
   42.099815157116,
   0.000936053346,
   1.000143995088,
   0.003874197707,
   1.000092032572,
   6.486369814039,
   42.101313320826,
   -0.014222396391,
   0.997812138351,
   0.005372361416,
   1.000127621839),
  ('path',
   3,
   0.005535055351,
   7.497186540633,
   0.028763765938,
   0.006383624927,
   3,
   0,
   126.287822878229,
   0.005535055351,
   6.498248342314,
   42.099815157116,
   -0.002343868116,
   0.999639437756,
   0.003874197707,
   1.000092032572,
   6.487037724611,
   42.107606679035,
   -0.01355448582,
   0.997914884463,
   0.011665719626,
   1.000277122197),
  ('plugin',
   4,
   0.007380073801,
   7.082149041354,
   0.036228572991,
   0.008040310929,
   4,
   0,
   168.383763837638,
   0.007380073801,
   6.499154488332,
   42.099815157116,
   -0.001437722098,
   0.999778832135,
   0.003874197707,
   1.000092032572,
   6.485581689024,
   42.111524163569,
   -0.015010521406,
   0.997690899395,
   0.015583204159,
   1.000370183058),
  ('print',
   5,
   0.009225092251,
   6.760220946467,
   0.043227196393,
   0.009593535458,
   5,
   0,
   210.479704797048,
   0.009225092251,
   6.499828292355,
   42.099815157116,
   -0.000763918075,
   0.999882484849,
   0.003874197707,
   1.000092032572,
   6.484804047285,
   42.085661080074,
   -0.015788163145,
   0.997571273103,
   -0.010279879335,
   0.999755798799),
  ('re',
   3,
   0.005535055351,
   7.497186540633,
   0.028763765938,
   0.006383624927,
   3,
   0,
   126.287822878229,
   0.005535055351,
   6.498248342314,
   42.099815157116,
   -0.002343868116,
   0.999639437756,
   0.003874197707,
   1.000092032572,
   6.487037724611,
   42.107606679035,
   -0.01355448582,
   0.997914884463,
   0.011665719626,
   1.000277122197),
  ('read_text',
   6,
   0.011070110701,
   6.497186540633,
   0.049854315855,
   0.011064311054,
   6,
   0,
   252.575645756458,
   0.011070110701,
   6.500365249944,
   42.099815157116,
   -0.000226960486,
   0.999965086183,
   0.003874197707,
   1.000092032572,
   6.484570482703,
   42.089552238806,
   -0.016021727727,
   0.997535343364,
   -0.006388720604,
   0.999848234284),
  ('readme',
   3,
   0.005535055351,
   7.497186540633,
   0.028763765938,
   0.006383624927,
   3,
   0,
   126.287822878229,
   0.005535055351,
   6.498248342314,
   42.099815157116,
   -0.002343868116,
   0.999639437756,
   0.003874197707,
   1.000092032572,
   6.487037724611,
   42.107606679035,
   -0.01355448582,
   0.997914884463,
   0.011665719626,
   1.000277122197),
  ('report',
   27,
   0.049815498155,
   4.32726153919,
   0.149418056562,
   0.033160777087,
   27,
   0,
   1136.590405904059,
   0.049815498155,
   6.504561914189,
   42.099815157116,
   0.003969703759,
   1.000610668018,
   0.003874197707,
   1.000092032572,
   6.540813399154,
   42.143689320388,
   0.040221188723,
   1.006187311467,
   0.047748360979,
   1.001134274704),
  ('root',
   9,
   0.016605166052,
   5.912224039912,
   0.068048658334,
   0.015102233572,
   9,
   0,
   378.863468634686,
   0.016605166052,
   6.501528263776,
   42.099815157116,
   0.000936053346,
   1.000143995088,
   0.003874197707,
   1.000092032572,
   6.486369814039,
   42.101313320826,
   -0.014222396391,
   0.997812138351,
   0.005372361416,
   1.000127621839),
  ('run_sh',
   3,
   0.005535055351,
   7.497186540633,
   0.028763765938,
   0.006383624927,
   3,
   0,
   126.287822878229,
   0.005535055351,
   6.498248342314,
   42.099815157116,
   -0.002343868116,
   0.999639437756,
   0.003874197707,
   1.000092032572,
   6.487037724611,
   42.107606679035,
   -0.01355448582,
   0.997914884463,
   0.011665719626,
   1.000277122197),
  ('runbook',
   3,
   0.005535055351,
   7.497186540633,
   0.028763765938,
   0.006383624927,
   3,
   0,
   126.287822878229,
   0.005535055351,
   6.498248342314,
   42.099815157116,
   -0.002343868116,
   0.999639437756,
   0.003874197707,
   1.000092032572,
   6.487037724611,
   42.107606679035,
   -0.01355448582,
   0.997914884463,
   0.011665719626,
   1.000277122197),
  ('sdf',
   5,
   0.009225092251,
   6.760220946467,
   0.043227196393,
   0.009593535458,
   5,
   0,
   210.479704797048,
   0.009225092251,
   6.499828292355,
   42.099815157116,
   -0.000763918075,
   0.999882484849,
   0.003874197707,
   1.000092032572,
   6.484804047285,
   42.085661080074,
   -0.015788163145,
   0.997571273103,
   -0.010279879335,
   0.999755798799),
  ('sdf_seeds',
   5,
   0.009225092251,
   6.760220946467,
   0.043227196393,
   0.009593535458,
   5,
   0,
   210.479704797048,
   0.009225092251,
   6.499828292355,
   42.099815157116,
   -0.000763918075,
   0.999882484849,
   0.003874197707,
   1.000092032572,
   6.484804047285,
   42.085661080074,
   -0.015788163145,
   0.997571273103,
   -0.010279879335,
   0.999755798799),
  ('search_one',
   9,
   0.016605166052,
   5.912224039912,
   0.068048658334,
   0.015102233572,
   9,
   0,
   378.863468634686,
   0.016605166052,
   6.501528263776,
   42.099815157116,
   0.000936053346,
   1.000143995088,
   0.003874197707,
   1.000092032572,
   6.486369814039,
   42.101313320826,
   -0.014222396391,
   0.997812138351,
   0.005372361416,
   1.000127621839),
  ('seed_default',
   8,
   0.014760147601,
   6.082149041354,
   0.062226191288,
   0.01381003679,
   8,
   0,
   336.767527675277,
   0.014760147601,
   6.501194050342,
   42.099815157116,
   0.000601839912,
   1.000092582321,
   0.003874197707,
   1.000092032572,
   6.485407912286,
   42.097378277154,
   -0.015184298145,
   0.997664166948,
   0.001437317744,
   1.000034143856),
  ('seeds_match',
   6,
   0.011070110701,
   6.497186540633,
   0.049854315855,
   0.011064311054,
   6,
   0,
   252.575645756458,
   0.011070110701,
   6.500365249944,
   42.099815157116,
   -0.000226960486,
   0.999965086183,
   0.003874197707,
   1.000092032572,
   6.484570482703,
   42.089552238806,
   -0.016021727727,
   0.997535343364,
   -0.006388720604,
   0.999848234284),
  ('self',
   6,
   0.011070110701,
   6.497186540633,
   0.049854315855,
   0.011064311054,
   6,
   0,
   252.575645756458,
   0.011070110701,
   6.500365249944,
   42.099815157116,
   -0.000226960486,
   0.999965086183,
   0.003874197707,
   1.000092032572,
   6.484570482703,
   42.089552238806,
   -0.016021727727,
   0.997535343364,
   -0.006388720604,
   0.999848234284),
  ('sorted',
   3,
   0.005535055351,
   7.497186540633,
   0.028763765938,
   0.006383624927,
   3,
   0,
   126.287822878229,
   0.005535055351,
   6.498248342314,
   42.099815157116,
   -0.002343868116,
   0.999639437756,
   0.003874197707,
   1.000092032572,
   6.487037724611,
   42.107606679035,
   -0.01355448582,
   0.997914884463,
   0.011665719626,
   1.000277122197),
  ('str',
   21,
   0.038745387454,
   4.689831618575,
   0.125951318889,
   0.027952736808,
   21,
   0,
   884.014760147601,
   0.038745387454,
   6.503877208263,
   42.099815157116,
   0.003284997833,
   1.000505338241,
   0.003874197707,
   1.000092032572,
   6.516569242735,
   42.119001919386,
   0.015977032305,
   1.002457781043,
   0.023060959976,
   1.000547819088),
  ('suction',
   7,
   0.012915129151,
   6.274794119296,
   0.056172492558,
   0.012466522099,
   7,
   0,
   294.671586715867,
   0.012915129151,
   6.500811783992,
   42.099815157116,
   0.000219573562,
   1.000033777471,
   0.003874197707,
   1.000092032572,
   6.484792617912,
   42.093457943925,
   -0.015799592518,
   0.997569514899,
   -0.002483015484,
   0.999941015323),
  ('tag',
   5,
   0.009225092251,
   6.760220946467,
   0.043227196393,
   0.009593535458,
   5,
   0,
   210.479704797048,
   0.009225092251,
   6.499828292355,
   42.099815157116,
   -0.000763918075,
   0.999882484849,
   0.003874197707,
   1.000092032572,
   6.484804047285,
   42.085661080074,
   -0.015788163145,
   0.997571273103,
   -0.010279879335,
   0.999755798799),
  ('text',
   19,
   0.035055350554,
   4.83422152791,
   0.11746441591,
   0.026069214131,
   19,
   0,
   799.822878228782,
   0.035055350554,
   6.503603398187,
   42.099815157116,
   0.003011187757,
   1.000463217451,
   0.003874197707,
   1.000092032572,
   6.509647672375,
   42.110898661568,
   0.009055461944,
   1.001393021074,
   0.014957702158,
   1.000355324096),
  ('torque',
   6,
   0.011070110701,
   6.497186540633,
   0.049854315855,
   0.011064311054,
   6,
   0,
   252.575645756458,
   0.011070110701,
   6.500365249944,
   42.099815157116,
   -0.000226960486,
   0.999965086183,
   0.003874197707,
   1.000092032572,
   6.484570482703,
   42.089552238806,
   -0.016021727727,
   0.997535343364,
   -0.006388720604,
   0.999848234284),
  ('track_bounds',
   3,
   0.005535055351,
   7.497186540633,
   0.028763765938,
   0.006383624927,
   3,
   0,
   126.287822878229,
   0.005535055351,
   6.498248342314,
   42.099815157116,
   -0.002343868116,
   0.999639437756,
   0.003874197707,
   1.000092032572,
   6.487037724611,
   42.107606679035,
   -0.01355448582,
   0.997914884463,
   0.011665719626,
   1.000277122197),
  ('type',
   5,
   0.009225092251,
   6.760220946467,
   0.043227196393,
   0.009593535458,
   5,
   0,
   210.479704797048,
   0.009225092251,
   6.499828292355,
   42.099815157116,
   -0.000763918075,
   0.999882484849,
   0.003874197707,
   1.000092032572,
   6.484804047285,
   42.085661080074,
   -0.015788163145,
   0.997571273103,
   -0.010279879335,
   0.999755798799),
  ('value',
   3,
   0.005535055351,
   7.497186540633,
   0.028763765938,
   0.006383624927,
   3,
   0,
   126.287822878229,
   0.005535055351,
   6.498248342314,
   42.099815157116,
   -0.002343868116,
   0.999639437756,
   0.003874197707,
   1.000092032572,
   6.487037724611,
   42.107606679035,
   -0.01355448582,
   0.997914884463,
   0.011665719626,
   1.000277122197),
  ('values',
   3,
   0.005535055351,
   7.497186540633,
   0.028763765938,
   0.006383624927,
   3,
   0,
   126.287822878229,
   0.005535055351,
   6.498248342314,
   42.099815157116,
   -0.002343868116,
   0.999639437756,
   0.003874197707,
   1.000092032572,
   6.487037724611,
   42.107606679035,
   -0.01355448582,
   0.997914884463,
   0.011665719626,
   1.000277122197),
  ('warnings',
   4,
   0.007380073801,
   7.082149041354,
   0.036228572991,
   0.008040310929,
   4,
   0,
   168.383763837638,
   0.007380073801,
   6.499154488332,
   42.099815157116,
   -0.001437722098,
   0.999778832135,
   0.003874197707,
   1.000092032572,
   6.485581689024,
   42.111524163569,
   -0.015010521406,
   0.997690899395,
   0.015583204159,
   1.000370183058),
  ('world',
   3,
   0.005535055351,
   7.497186540633,
   0.028763765938,
   0.006383624927,
   3,
   0,
   126.287822878229,
   0.005535055351,
   6.498248342314,
   42.099815157116,
   -0.002343868116,
   0.999639437756,
   0.003874197707,
   1.000092032572,
   6.487037724611,
   42.107606679035,
   -0.01355448582,
   0.997914884463,
   0.011665719626,
   1.000277122197)])
EXPECTED_SUMMARY = [0.243542435424,
 4.106060606061,
 3.0,
 4.26624804248]
EXPECTED_BANDS = {'above_mean': ['ParseError',
                'Path',
                'add',
                'add_argument',
                'args',
                'belt_default',
                'book',
                'bounds',
                'c',
                'caps',
                'checks',
                'close',
                'default',
                'dict',
                'doc',
                'doc_seeds',
                'efforts',
                'elem',
                'exc',
                'float',
                'get',
                'group',
                'int',
                'list',
                'overrides',
                'parser',
                'print',
                'read_text',
                'report',
                'root',
                'sdf',
                'sdf_seeds',
                'search_one',
                'seed_default',
                'seeds_match',
                'self',
                'str',
                'suction',
                'tag',
                'text',
                'torque',
                'type'],
 'at_mean': [],
 'below_mean': ['ArgumentParser',
                'ET',
                'Exception',
                'I',
                'Match',
                'OSError',
                'Report',
                'TOL',
                'ValueError',
                '__doc__',
                '__file__',
                '__name__',
                'a',
                'abs',
                'action',
                'all',
                'append',
                'argparse',
                'argv',
                'b',
                'belt',
                'belt_mm',
                'book_seeds',
                'bool',
                'check',
                'dataclass',
                'default_factory',
                'defaults',
                'description',
                'detail',
                'dumps',
                'e',
                'encoding',
                'ensure_ascii',
                'exit',
                'failed',
                'failures',
                'field',
                'findtext',
                'flags',
                'floats',
                'fromstring',
                'help',
                'high',
                'indent',
                'isfinite',
                'iter',
                'json',
                'len',
                'low',
                'main',
                'match',
                'math',
                'name',
                'object',
                'parent',
                'parse_args',
                'parse_readme',
                'parse_run_sh',
                'parse_runbook',
                'parse_world',
                'path',
                'pattern',
                'plugin',
                'property',
                're',
                'readme',
                'resolve',
                'run_checks',
                'run_sh',
                'runbook',
                's',
                'search',
                'seed',
                'seed_values',
                'set',
                'sorted',
                'splitlines',
                'status',
                'strict',
                'strip',
                'sum',
                'sys',
                'track_bounds',
                'tuple',
                'value',
                'values',
                'warnings',
                'what',
                'world']}
EXPECTED_BAND_COUNTS = {'above_mean': 42, 'at_mean': 0, 'below_mean': 90}
EXPECTED_TOP_SHARES = [0.049815498155, 0.19557195572, 0.291512915129]
EXPECTED_TOP10 = [(1, 'report', 27),
 (2, 'float', 22),
 (3, 'str', 21),
 (4, 'text', 19),
 (5, 'add', 17),
 (6, 'int', 14),
 (7, 'group', 11),
 (8, 'ParseError', 9),
 (9, 'Path', 9),
 (10, 'args', 9)]
EXPECTED_BOTTOM10 = [(1, 'ArgumentParser', 1),
 (2, 'Exception', 1),
 (3, 'I', 1),
 (4, 'Match', 1),
 (5, 'OSError', 1),
 (6, 'ValueError', 1),
 (7, '__doc__', 1),
 (8, '__file__', 1),
 (9, '__name__', 1),
 (10, 'abs', 1)]
EXPECTED_FOF = {1: 31,
 2: 32,
 3: 19,
 4: 8,
 5: 13,
 6: 7,
 7: 6,
 8: 3,
 9: 6,
 11: 1,
 14: 1,
 17: 1,
 19: 1,
 21: 1,
 22: 1,
 27: 1}
EXPECTED_FIRST10 = ['TOL',
 'dataclass',
 'Report',
 'checks',
 'list',
 'dict',
 'str',
 'str',
 'field',
 'default_factory']
EXPECTED_LAST10 = ['failures',
 'report',
 'warnings',
 'report',
 'failed',
 'failed',
 '__name__',
 'exit',
 'sys',
 'main']
EXPECTED_SHA256 = (
    "2219adf820e46b3e51140784e94f7bc56d368ef4f3aa2d52d40236db2a25c614")
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_OCCURRENCES = 0


def r12(x):
    return round(float(x), 12) or 0.0


def ratio(a, b):
    return a / b if b > 0 else 0.0


def identifier_stream():
    tree = ast.parse(SCRIPT.read_text())
    found = []

    def walk(node):
        ident = None
        if isinstance(node, ast.Name):
            ident = node.id
        elif isinstance(node, ast.arg):
            ident = node.arg
        elif isinstance(node, (ast.FunctionDef,
                               ast.AsyncFunctionDef,
                               ast.ClassDef)):
            ident = node.name
        elif isinstance(node, ast.Attribute):
            ident = node.attr
        elif isinstance(node, ast.keyword) \
                and node.arg is not None:
            ident = node.arg
        if ident is not None:
            found.append((node.lineno, node.col_offset,
                          len(found), ident))
        for child in ast.iter_child_nodes(node):
            walk(child)

    walk(tree)
    found.sort(key=lambda item: item[:3])
    return [item[3] for item in found]


def frequencies(ids):
    return Counter(ids)


def at_frequency(ids, target):
    return sorted(x for x, f in frequencies(ids).items()
                  if f == target)


def median_of(vals):
    if not vals:
        return 0.0
    vals = sorted(vals)
    h = (len(vals) - 1) * 0.5
    lo, hi = math.floor(h), math.ceil(h)
    return vals[lo] + (h - lo) * (vals[hi] - vals[lo])


def mean_of(vals):
    return sum(vals) / len(vals) if vals else 0.0


def pop_std(vals):
    if not vals:
        return 0.0
    mu = mean_of(vals)
    return math.sqrt(
        sum((v - mu) ** 2 for v in vals) / len(vals))


def stats4(vals):
    if not vals:
        return (0.0, 0.0, 0.0, 0.0)
    return (r12(mean_of(vals)), r12(median_of(vals)),
            r12(min(vals)), r12(max(vals)))


def vk_of(freq):
    return Counter(f for f in freq.values() if f > 0)


def plugin_from_freq(freq):
    freq = {x: f for x, f in freq.items() if f > 0}
    n = sum(freq.values())
    if not n:
        return 0.0
    return -sum((f / n) * math.log(f / n)
                for f in freq.values())


def digamma(x):
    if x <= 0:
        return 0.0
    result = 0.0
    while x < 10:
        result -= 1.0 / x
        x += 1.0
    inv = 1.0 / x
    inv2 = inv * inv
    result += (math.log(x) - 0.5 * inv
               - inv2 / 12.0 + inv2 ** 2 / 120.0
               - inv2 ** 3 / 252.0)
    return result


def trigamma(x):
    if x <= 0:
        return 0.0
    result = 0.0
    while x < 10:
        result += 1.0 / (x * x)
        x += 1.0
    inv = 1.0 / x
    inv2 = inv * inv
    result += (inv + 0.5 * inv2 + inv * inv2 / 6.0
               - inv2 ** 2 * inv / 30.0
               + inv2 ** 3 * inv / 42.0)
    return result


ALPHAS = [10 ** (-3 + 0.25 * j) for j in range(17)]


def nsb_raw(freqs, n=None, v=None, js=None,
            log_prior=None):
    """Raw NSB dict for frequency list freqs.

    n/v override the N/V used in A and L_j only;
    js selects grid indices; log_prior is a list of
    log prior weights aligned with js (default 0).
    """
    freqs = [f for f in freqs if f > 0]
    if n is None:
        n = sum(freqs)
    if v is None:
        v = len(freqs)
    if js is None:
        js = list(range(17))
    if log_prior is None:
        log_prior = [0.0] * len(js)
    rows = []
    for j, lp in zip(js, log_prior):
        a = ALPHAS[j]
        big_a = n + v * a
        if big_a > 0 and v > 0:
            e_val = digamma(big_a + 1) - sum(
                ((f + a) / big_a)
                * digamma(f + a + 1) for f in freqs)
            hq = -sum(((f + a) / big_a)
                      * math.log((f + a) / big_a)
                      for f in freqs)
            log_w = (math.lgamma(v * a)
                     - math.lgamma(big_a)
                     + sum(math.lgamma(f + a)
                           - math.lgamma(a)
                           for f in freqs) + lp)
        else:
            e_val = hq = 0.0
            log_w = float("-inf")
        rows.append({"j": j, "a": a, "log_w": log_w,
                     "e": e_val, "hq": hq})
    finite = [r["log_w"] for r in rows
              if math.isfinite(r["log_w"])]
    top = max(finite) if finite else 0.0
    denom = sum(math.exp(r["log_w"] - top)
                for r in rows
                if math.isfinite(r["log_w"]))
    cum = 0.0
    for r in rows:
        r["w"] = (math.exp(r["log_w"] - top) / denom
                  if denom > 0
                  and math.isfinite(r["log_w"])
                  else 0.0)
        cum += r["w"]
        r["cum"] = cum
        r["log_rel"] = (r["log_w"] - top
                        if math.isfinite(r["log_w"])
                        else 0.0)
    primary = sum(r["w"] * r["e"] for r in rows)
    map_row = rows[0] if rows else None
    for r in rows:
        if map_row is None or r["w"] > map_row["w"]:
            map_row = r
    return {"rows": rows, "primary": primary,
            "map": map_row, "n": n, "v": v}


EULER_GAMMA = 0.5772156649015328606


def grassberger_term(k):
    harmonic = sum(1 / j for j in range(1, k))
    psi_k = -EULER_GAMMA + harmonic
    alt = sum(((-1) ** (j - 1)) / j
              for j in range(1, k))
    integral = (math.log(2)
                - ((-1) ** (k - 1))
                * (math.log(2) - alt))
    return -psi_k + ((-1) ** k) * integral


def hs_entropy_value(freq):
    freq = {x: f for x, f in freq.items() if f > 0}
    n, v = sum(freq.values()), len(freq)
    if not n or not v:
        return 0.0
    s2 = sum((f / n) ** 2 for f in freq.values())
    raw = ((1 - s2) / ((n - 1) * (s2 - 1 / v))
           if n > 1 and s2 > 1 / v else 0.0)
    lam = min(max(raw, 0.0), 1.0)
    total = 0.0
    for f in freq.values():
        q = lam / v + (1 - lam) * (f / n)
        if q > 0:
            total -= q * math.log(q)
    return total


def comparators_raw(ids):
    freq = frequencies(ids)
    n, v = len(ids), len(freq)
    ent_labels = ("miller_madow", "panzeri_treves",
                  "grassberger", "hausser_strimmer",
                  "chao_shen", "basharin_sd",
                  "jackknife_entropy", "simpson",
                  "gini_simpson", "renyi_2",
                  "berger_parker")
    rich_labels = ("chao1", "chao1_bc", "zelterman",
                   "chao_bunge10", "chao_lee",
                   "efron_thisted10",
                   "good_toulmin10", "jackknife1",
                   "jackknife2", "bootstrap",
                   "good_turing_v_over_c", "margalef",
                   "menhinick", "ttr")
    if not n or not v:
        return ([(label, 0.0) for label in ent_labels],
                [(label, 0.0) for label in rich_labels],
                0.0)
    vk = vk_of(freq)
    v1, v2 = vk.get(1, 0), vk.get(2, 0)
    h = plugin_from_freq(freq)
    corr = (v - 1) / (2 * n)
    s_val = sum(n / f for f in freq.values())
    panzeri = h + corr + (s_val - 1) / (12 * n * n)
    grassberger = sum(
        (f / n) * (math.log(n) + grassberger_term(f))
        for f in freq.values())
    coverage = 1 - v1 / n
    h_cs = 0.0
    for f in freq.values():
        ph = coverage * f / n
        denom = 1 - (1 - ph) ** n
        if ph > 0 and denom > 0:
            h_cs -= ph * math.log(ph) / denom
    m2 = sum((f / n) * math.log(f / n) ** 2
             for f in freq.values())
    q_var = max(m2 - h * h, 0.0)
    sd_b = math.sqrt(q_var / n + (v - 1) / (2 * n * n))
    if n >= 2:
        loo_mean = 0.0
        for ident, f in freq.items():
            reduced = dict(freq)
            reduced[ident] -= 1
            loo_mean += (f / n) * plugin_from_freq(
                reduced)
        jackknife = n * h - (n - 1) * loo_mean
    else:
        jackknife = h
    ps = [f / n for f in freq.values()]
    simpson = sum(p * p for p in ps)
    entropy = [
        ("miller_madow", h + corr),
        ("panzeri_treves", panzeri),
        ("grassberger", grassberger),
        ("hausser_strimmer", hs_entropy_value(freq)),
        ("chao_shen", h_cs),
        ("basharin_sd", sd_b),
        ("jackknife_entropy", jackknife),
        ("simpson", simpson),
        ("gini_simpson", 1 - simpson),
        ("renyi_2", -math.log(simpson)
         if simpson > 0 else 0.0),
        ("berger_parker", max(ps)),
    ]
    chao1 = (v + v1 ** 2 / (2 * v2) if v2 > 0
             else v + v1 * (v1 - 1) / 2)
    chao1_bc = v + v1 * (v1 - 1) / (2 * (v2 + 1))
    lam_z = 2 * v2 / v1 if v1 else 0.0
    q_z = 1 - math.exp(-lam_z)
    zelterman = v / q_z if q_z > 0 else float(v)
    n_rare = sum(k * vk.get(k, 0) for k in range(1, 11))
    q_rare = sum(k * k * vk.get(k, 0)
                 for k in range(1, 11))
    theta = (1 - v1 * q_rare / n_rare ** 2
             if n_rare else 0.0)
    s_abund = sum(1 for f in freq.values() if f > 10)
    d2_rare = sum(1 for f in freq.values()
                  if 2 <= f <= 10)
    chao_bunge = (s_abund + d2_rare / theta
                  if theta > 0 else float(v))
    if coverage > 0 and n > 1:
        kk = sum(f * (f - 1) for f in freq.values())
        gamma2 = max(v / coverage * kk / (n * (n - 1))
                     - 1.0, 0.0)
        chao_lee = v / coverage + v1 / coverage * gamma2
    else:
        chao_lee = float(v)
    s10 = v + sum(((-1) ** (k + 1)) * vk.get(k, 0)
                  for k in range(1, 11))
    jack1 = v + v1 * (n - 1) / n
    jack2 = (v + v1 * (2 * n - 3) / n
             - v2 * (n - 2) ** 2 / (n * (n - 1))
             if n >= 2 else 0.0)
    bootstrap = v + sum((1 - f / n) ** n
                        for f in freq.values())
    good_turing = (v / coverage if coverage > 0
                   else float(v))
    richness = [
        ("chao1", chao1), ("chao1_bc", chao1_bc),
        ("zelterman", zelterman),
        ("chao_bunge10", chao_bunge),
        ("chao_lee", chao_lee),
        ("efron_thisted10", float(s10)),
        ("good_toulmin10", float(s10)),
        ("jackknife1", jack1),
        ("jackknife2", jack2),
        ("bootstrap", bootstrap),
        ("good_turing_v_over_c", good_turing),
        ("margalef", (v - 1) / math.log(n)
         if n > 1 else 0.0),
        ("menhinick", v / math.sqrt(n)),
        ("ttr", v / n),
    ]
    return entropy, richness, sd_b




def dirichlet_at(freqs, beta, n=None, v=None):
    """(H(beta), Hq(beta), A) for frequency list."""
    freqs = [f for f in freqs if f > 0]
    if n is None:
        n = sum(freqs)
    if v is None:
        v = len(freqs)
    big_a = n + v * beta
    if big_a <= 0 or not freqs:
        return 0.0, 0.0, big_a
    h_val = digamma(big_a + 1) - sum(
        ((f + beta) / big_a)
        * digamma(f + beta + 1) for f in freqs)
    hq = -sum(((f + beta) / big_a)
              * math.log((f + beta) / big_a)
              for f in freqs if f + beta > 0)
    return h_val, hq, big_a



def wb_at_reserve(freqs, reserve):
    """H(R) over seen types for frequency list."""
    freqs = [f for f in freqs if f > 0]
    n = sum(freqs)
    if not n or reserve >= 1:
        return 0.0
    return -sum((1 - reserve) * (f / n)
                * math.log((1 - reserve) * (f / n))
                for f in freqs)


def wb_full(freqs, reserve, split):
    base = wb_at_reserve(freqs, reserve)
    if reserve > 0 and split > 0:
        return base + reserve * math.log(split / reserve)
    return base


def wb_primary(freq):
    """Raw (H_wb, H_full, R) for freq dict."""
    freq = {x: f for x, f in freq.items() if f > 0}
    freqs = list(freq.values())
    n = sum(freqs)
    if not n:
        return 0.0, 0.0, 0.0
    v1 = sum(1 for f in freqs if f == 1)
    reserve = v1 / (n + v1) if n + v1 > 0 else 0.0
    return (wb_at_reserve(freqs, reserve),
            wb_full(freqs, reserve, v1), reserve)


def entropy_of(qs):
    return -sum(q * math.log(q) for q in qs if q > 0)


def divergences(ps, qs):
    """(L1, L2, KL(q||p), KL(p||q), JS) raw."""
    l1 = sum(abs(q - p) for q, p in zip(qs, ps))
    l2 = math.sqrt(sum((q - p) ** 2
                       for q, p in zip(qs, ps)))
    kl_qp = sum(q * math.log(q / p)
                for q, p in zip(qs, ps)
                if q > 0 and p > 0)
    kl_pq = sum(p * math.log(p / q)
                for q, p in zip(qs, ps)
                if q > 0 and p > 0)
    js_div = 0.0
    for q, p in zip(qs, ps):
        m = 0.5 * (p + q)
        if p > 0 and m > 0:
            js_div += 0.5 * p * math.log(p / m)
        if q > 0 and m > 0:
            js_div += 0.5 * q * math.log(q / m)
    return l1, l2, kl_qp, kl_pq, js_div


def kn_qs(freqs, discount=0.75, lam=None,
          lower=None):
    """(qs, lambda) absolute-discounting q list."""
    freqs = [f for f in freqs if f > 0]
    n, v = sum(freqs), len(freqs)
    if not n or not v:
        return [], 0.0
    if lam is None:
        lam = discount * v / n
    if lower is None:
        lower = [1 / v] * v
    qs = [max(f - discount, 0.0) / n + lam * u
          for f, u in zip(freqs, lower)]
    return qs, lam


def mkn_discounts(freq):
    """(Y, raw D1/D2/D3, clipped D1/D2/D3)."""
    freq = {x: f for x, f in freq.items() if f > 0}
    vk = vk_of(freq)
    v1, v2 = vk.get(1, 0), vk.get(2, 0)
    v3, v4 = vk.get(3, 0), vk.get(4, 0)
    y_val = (v1 / (v1 + 2 * v2)
             if v1 + 2 * v2 > 0 else 0.0)
    d1 = 1 - 2 * y_val * v2 / v1 if v1 else 0.0
    d2 = 2 - 3 * y_val * v3 / v2 if v2 else 0.0
    d3 = 3 - 4 * y_val * v4 / v3 if v3 else 0.0
    clip = lambda d, cap: min(max(d, 0.0), cap)
    return (y_val, d1, d2, d3, clip(d1, 1.0),
            clip(d2, 2.0), clip(d3, 3.0))


def mkn_qs(freq):
    """(qm list aligned with freq values, lambda)."""
    freq = {x: f for x, f in freq.items() if f > 0}
    freqs = list(freq.values())
    n, v = sum(freqs), len(freqs)
    if not n or not v:
        return [], 0.0
    _, _, _, _, c1, c2, c3 = mkn_discounts(freq)

    def disc(f):
        return c1 if f == 1 else c2 if f == 2 else c3

    lam = sum(disc(f) for f in freqs) / n
    qs = [max(f - disc(f), 0.0) / n + lam / v
          for f in freqs]
    return qs, lam


def kn_primary(freq):
    """Raw (H_kn, H_mkn, lambda) for freq dict."""
    freq = {x: f for x, f in freq.items() if f > 0}
    freqs = list(freq.values())
    if not freqs:
        return 0.0, 0.0, 0.0
    qs, lam = kn_qs(freqs)
    qms, _ = mkn_qs(freq)
    return entropy_of(qs), entropy_of(qms), lam


def lambda_wb_of(freq):
    """lambda_wb=V_1/(N+V_1) for freq dict."""
    freq = {x: f for x, f in freq.items() if f > 0}
    n = sum(freq.values())
    v1 = sum(1 for f in freq.values() if f == 1)
    return ratio(v1, n + v1)


def jm_qs(freqs, lam=0.1, lower=None):
    """Jelinek-Mercer q list for frequency list."""
    freqs = [f for f in freqs if f > 0]
    n, v = sum(freqs), len(freqs)
    if not n or not v:
        return []
    if lower is None:
        lower = [1 / v] * v
    return [(1 - lam) * (f / n) + lam * u
            for f, u in zip(freqs, lower)]


def jm_primary(freq):
    """Raw (H_jm, lambda_wb) for freq dict."""
    freq = {x: f for x, f in freq.items() if f > 0}
    freqs = list(freq.values())
    if not freqs:
        return 0.0, 0.0
    return (entropy_of(jm_qs(freqs)),
            lambda_wb_of(freq))


def katz_raw(freq, threshold=5, discount=0.75,
             lower=None, n_q=None, v_u=None):
    """Raw Katz dict for freq dict.

    lower: u list aligned with freq values (default
    uniform 1/V); n_q overrides N in (f-d)/N only;
    v_u overrides V in u=1/V only (lower ignored).
    """
    freq = {x: f for x, f in freq.items() if f > 0}
    freqs = list(freq.values())
    n, v = sum(freqs), len(freqs)
    if not n or not v:
        return {"h": 0.0, "alpha": 0.0, "r": 0.0,
                "qs": [], "seen": [], "sum_seen": 0.0}
    seen = [f > threshold for f in freqs]
    denom_n = n if n_q is None else n_q
    qs = [(f - discount) / denom_n if s else 0.0
          for f, s in zip(freqs, seen)]
    sum_seen = sum(q for q, s in zip(qs, seen) if s)
    reserve = 1.0 - sum_seen
    if not any(not s for s in seen):
        alpha = 0.0
        if sum_seen > 0:
            qs = [q / sum_seen if s else 0.0
                  for q, s in zip(qs, seen)]
            sum_seen = sum(qs)
    else:
        if lower is None:
            u_val = 1.0 / (v if v_u is None else v_u) \
                if (v if v_u is None else v_u) else 0.0
            lower = [u_val] * v
        sum_b_u = sum(u for u, s in zip(lower, seen)
                      if not s)
        alpha = reserve / sum_b_u if sum_b_u else 0.0
        qs = [q if s else alpha * u
              for q, s, u in zip(qs, seen, lower)]
    return {"h": entropy_of(qs), "alpha": alpha,
            "r": reserve, "qs": qs, "seen": seen,
            "sum_seen": sum_seen}


def katz_primary(freq):
    """Raw (H_katz, alpha, R) for freq dict."""
    raw = katz_raw(freq)
    return raw["h"], raw["alpha"], raw["r"]



def sb_raw(freq, threshold=5, alpha=0.4,
           lower=None, n_s=None, v_u=None):
    """Raw stupid-backoff dict for freq dict.

    lower: u list aligned with freq values (default
    uniform 1/V); n_s overrides N in r_i=f_i/N on
    S only; v_u overrides V in u=1/V only (lower
    ignored then).
    """
    freq = {x: f for x, f in freq.items() if f > 0}
    freqs = list(freq.values())
    n, v = sum(freqs), len(freqs)
    if not n or not v:
        return {"h": 0.0, "z": 0.0, "qs": [],
                "rs": [], "seen": []}
    seen = [f > threshold for f in freqs]
    denom_n = n if n_s is None else n_s
    if lower is None:
        vv = v if v_u is None else v_u
        u_val = 1.0 / vv if vv else 0.0
        lower = [u_val] * v
    rs = [f / denom_n if s and denom_n else
          alpha * u if not s else 0.0
          for f, s, u in zip(freqs, seen, lower)]
    z = sum(rs)
    qs = [r / z if z else 0.0 for r in rs]
    return {"h": entropy_of(qs), "z": z, "qs": qs,
            "rs": rs, "seen": seen}


def sb_primary(freq):
    """Raw (H_sb, Z) for freq dict."""
    raw = sb_raw(freq)
    return raw["h"], raw["z"]



def sgt_regression(freq, kmax=10, weighted=False,
                   use_z=True, slope_fixed=None):
    """(ks, z_of_k, a, b, r2, residuals) Gale-Sampson.

    Observed k>=1 with V_k>0 sorted; q previous
    observed k (0 if none), t next observed k
    (2k-q if none), Z_k=2*V_k/(t-q). OLS of ln Z_k
    (or ln V_k if use_z False) on ln k over points
    k<=kmax (all if kmax None); weighted uses V_k
    weights; slope_fixed forces b with
    a=mean(y-b*ln k). Fewer than 2 points: b=0 (or
    slope_fixed) and a=ln Z at sole point, else 0.
    """
    freq = {x: f for x, f in freq.items() if f > 0}
    vk = vk_of(freq)
    observed = sorted(k for k, c in vk.items()
                      if c > 0)
    z_of_k = {}
    for idx, k in enumerate(observed):
        q = observed[idx - 1] if idx else 0
        t = (observed[idx + 1]
             if idx + 1 < len(observed) else 2 * k - q)
        z_of_k[k] = ratio(2 * vk[k], t - q)
    ks = [k for k in observed
          if kmax is None or k <= kmax]
    if not ks:
        return ks, z_of_k, 0.0, 0.0, 0.0, []
    ys = [math.log(z_of_k[k]) if use_z and z_of_k[k] > 0
          else math.log(vk[k]) if not use_z else 0.0
          for k in ks]
    xs = [math.log(k) for k in ks]
    if slope_fixed is not None:
        b = slope_fixed
        a = mean_of([y - b * x for x, y in zip(xs, ys)])
    elif len(ks) < 2:
        b, a = 0.0, ys[0]
    else:
        ws = [vk[k] if weighted else 1.0 for k in ks]
        sw = sum(ws)
        mx = sum(w * x for w, x in zip(ws, xs)) / sw
        my = sum(w * y for w, y in zip(ws, ys)) / sw
        denom = sum(w * (x - mx) ** 2
                    for w, x in zip(ws, xs))
        b = (sum(w * (x - mx) * (y - my)
                 for w, x, y in zip(ws, xs, ys)) / denom
             if denom else 0.0)
        a = my - b * mx
    residuals = [y - (a + b * x)
                 for x, y in zip(xs, ys)]
    my = mean_of(ys)
    ss_tot = sum((y - my) ** 2 for y in ys)
    ss_res = sum(r * r for r in residuals)
    r2 = 1 - ss_res / ss_tot if ss_tot > 0 else 0.0
    return ks, z_of_k, a, b, r2, residuals


def sgt_fstar(k, b):
    """Smoothed adjusted frequency f*(k)."""
    if k < 1:
        return 0.0
    return (k + 1) * (1 + 1 / k) ** b


def sgt_raw(freq, kmax=10, weighted=False, use_z=True,
            slope_fixed=None, reserve=None,
            discount="smoothed"):
    """Raw simple-good-turing dict for freq dict.

    reserve overrides p0 (default V_1/N); discount
    is smoothed / raw_turing / none.
    """
    freq = {x: f for x, f in freq.items() if f > 0}
    freqs = list(freq.values())
    n, v = sum(freqs), len(freqs)
    ks, z_of_k, a, b, r2, residuals = sgt_regression(
        freq, kmax=kmax, weighted=weighted,
        use_z=use_z, slope_fixed=slope_fixed)
    if not n or not v:
        return {"h": 0.0, "p0": 0.0, "a": a, "b": b,
                "r2": r2, "ks": ks, "z_of_k": z_of_k,
                "residuals": residuals, "qs": [],
                "fstars": [], "sum_fstar": 0.0}
    vk = vk_of(freq)
    v1 = vk.get(1, 0)
    p0 = ratio(v1, n) if reserve is None else reserve

    def fstar_of(k):
        if discount == "none":
            return float(k)
        if discount == "raw_turing" \
                and vk.get(k + 1, 0) > 0 and vk.get(k, 0):
            return (k + 1) * vk[k + 1] / vk[k]
        return sgt_fstar(k, b)

    fstars = [fstar_of(f) for f in freqs]
    sum_fstar = sum(fstars)
    qs = [(1 - p0) * fs / sum_fstar if sum_fstar
          else 0.0 for fs in fstars]
    return {"h": entropy_of(qs), "p0": p0, "a": a,
            "b": b, "r2": r2, "ks": ks,
            "z_of_k": z_of_k, "residuals": residuals,
            "qs": qs, "fstars": fstars,
            "sum_fstar": sum_fstar}


def sgt_primary(freq):
    """Raw (H_sgt, p0, a, b) for freq dict."""
    raw = sgt_raw(freq)
    return raw["h"], raw["p0"], raw["a"], raw["b"]


def neighbour_counts(ids):
    """(left, right) distinct-neighbour count dicts."""
    left = {x: set() for x in set(ids)}
    right = {x: set() for x in set(ids)}
    for prev, cur in zip(ids, ids[1:]):
        left[cur].add(prev)
        right[prev].add(cur)
    return ({x: len(s) for x, s in left.items()},
            {x: len(s) for x, s in right.items()})


def huffman_tree(weights):
    """(lengths, codewords, merge_weights) for dict.

    Heap keyed exactly by (weight, height,
    min_identifier_in_subtree, creation_seq): leaves
    height 0, creation_seq = rank of identifier
    ascending; internal height 1+max(child heights),
    min_identifier = min of children, creation_seq
    in merge order starting at V; first popped is
    left/0-branch, second right/1-branch. V==1 ->
    length 1, codeword "0"; V==0 -> empty.
    """
    items = sorted(weights.items())
    if not items:
        return {}, {}, []
    if len(items) == 1:
        ident = items[0][0]
        return {ident: 1}, {ident: "0"}, []
    heap = [(w, 0, ident, seq, ("leaf", ident))
            for seq, (ident, w) in enumerate(items)]
    heapq.heapify(heap)
    seq = len(items)
    merges = []
    while len(heap) > 1:
        w1, h1, m1, _, left = heapq.heappop(heap)
        w2, h2, m2, _, right = heapq.heappop(heap)
        merges.append(w1 + w2)
        node = ("node", left, right)
        heapq.heappush(heap, (w1 + w2,
                              1 + max(h1, h2),
                              min(m1, m2), seq, node))
        seq += 1
    lengths, codewords = {}, {}

    def walk(node, prefix):
        if node[0] == "leaf":
            lengths[node[1]] = len(prefix)
            codewords[node[1]] = prefix
            return
        walk(node[1], prefix + "0")
        walk(node[2], prefix + "1")

    walk(heap[0][4], "")
    return lengths, codewords, merges


def canonical_codewords(lengths):
    """Standard canonical codes by (length, ident)."""
    out = {}
    code, prev = 0, 0
    for ident, length in sorted(
            lengths.items(),
            key=lambda kv: (kv[1], kv[0])):
        code <<= (length - prev)
        out[ident] = format(code, "b").zfill(length)
        code += 1
        prev = length
    return out


def shannon_fano(freq):
    """(lengths, codewords): types f desc, ident asc;
    recursively split minimizing |left-right|,
    ties smallest split index; left 0, right 1."""
    items = sorted(freq.items(),
                   key=lambda kv: (-kv[1], kv[0]))
    if not items:
        return {}, {}
    if len(items) == 1:
        return {items[0][0]: 1}, {items[0][0]: "0"}
    lengths, codewords = {}, {}

    def split(group, prefix):
        if len(group) == 1:
            lengths[group[0][0]] = len(prefix)
            codewords[group[0][0]] = prefix
            return
        total = sum(f for _, f in group)
        best_i, best_d, run = 1, None, 0
        for i in range(1, len(group)):
            run += group[i - 1][1]
            diff = abs(total - 2 * run)
            if best_d is None or diff < best_d:
                best_i, best_d = i, diff
        split(group[:best_i], prefix + "0")
        split(group[best_i:], prefix + "1")

    split(items, "")
    return lengths, codewords


def huffman_primary(freq):
    """(L, H_bits, redundancy, max_l) for freq dict."""
    freq = {x: f for x, f in freq.items() if f > 0}
    n, v = sum(freq.values()), len(freq)
    if not n or not v:
        return (0.0, 0.0, 0.0, 0)
    lengths, _, _ = huffman_tree(freq)
    h_bits = plugin_from_freq(freq) / math.log(2)
    length = sum(f * lengths[x]
                 for x, f in freq.items()) / n
    return (length, h_bits, length - h_bits,
            max(lengths.values()))


def adaptive_bits(ids, alpha, ks=()):
    """(total, {k: prefix total}) adaptive bits.

    Known alphabet V distinct types; every type count
    starts at alpha, update after each token.
    """
    v = len(set(ids))
    counts = {}
    total = 0.0
    prefix = {}
    wanted = set(ks)
    for t, ident in enumerate(ids, start=1):
        before = counts.get(ident, 0.0) + alpha
        denom = (t - 1) + alpha * v
        if denom > 0 and before > 0:
            total -= math.log2(before / denom)
        counts[ident] = counts.get(ident, 0.0) + 1
        if t in wanted:
            prefix[t] = total
    return total, prefix

def ceil_log2(x):
    return math.ceil(math.log2(x)) if x > 1 else 0


def lz78_parse(seq):
    """LZ78 parse; dictionary includes empty phrase.

    Returns dict with phrases (tuples), prefixes used,
    complete count, incomplete phrase or None, and
    dictionary size before each complete phrase.
    Dictionary size counts the empty phrase (index 0),
    so size = 1 + complete phrases added so far.
    """
    dictionary = {()}
    phrases = []
    prefixes = []
    bounds = []
    i, n = 0, len(seq)
    incomplete = None
    while i < n:
        j = i
        while j < n and tuple(seq[i:j + 1]) in dictionary:
            j += 1
        if j >= n:
            incomplete = tuple(seq[i:n])
            prefixes.append(incomplete)
            phrases.append(incomplete)
            break
        phrase = tuple(seq[i:j + 1])
        prefixes.append(tuple(seq[i:j]))
        bounds.append(len(dictionary))
        dictionary.add(phrase)
        phrases.append(phrase)
        i = j + 1
    complete = len(bounds)
    return {"phrases": phrases, "prefixes": prefixes,
            "bounds": bounds, "complete": complete,
            "incomplete": incomplete,
            "dict_size": len(dictionary)}


def lz_bits(seq, v_override=None):
    """(parse, B_lz78) with the stated bit convention.

    Complete phrase: ceil(log2(max(bound,1))) index
    bits, bound = dictionary size (incl. empty) before
    adding it, plus ceil(log2(max(V,1))) literal bits.
    Incomplete phrase: ceil(log2(max(dict_size,1)))
    bits only, dict_size at end of parse.
    """
    parse = lz78_parse(seq)
    v = (len(set(seq)) if v_override is None
         else v_override)
    literal = ceil_log2(max(v, 1))
    bits = sum(ceil_log2(max(b, 1)) + literal
               for b in parse["bounds"])
    if parse["incomplete"] is not None:
        bits += ceil_log2(max(parse["dict_size"], 1))
    return parse, float(bits)


def lz_core(seq):
    """Raw (H_bits, c, B_lz78, bits/token, norm)."""
    n = len(seq)
    freq = frequencies(seq)
    h_bits = (plugin_from_freq(freq) / math.log(2)
              if n else 0.0)
    parse, bits = lz_bits(seq)
    c = len(parse["phrases"])
    norm = (c * math.log2(n) / n if n > 1 else 0.0)
    return (h_bits, c, bits, ratio(bits, n), norm)


def symbol_key(x):
    # Identifiers are strings; relabelled probes use
    # ints. Numbers sort before strings so mixed
    # merged-symbol sequences stay orderable.
    return (1, x) if isinstance(x, str) else (0, x)


def sentinel_of(seq):
    sent = "__sentinel__"
    present = set(seq)
    while sent in present:
        sent += "_"
    return sent


def suffix_array(ranks):
    n = len(ranks)
    if n == 0:
        return []
    sa = list(range(n))
    rank = list(ranks)
    tmp = [0] * n
    k = 1
    while True:
        sa.sort(key=lambda i: (
            rank[i],
            rank[i + k] if i + k < n else -1))
        tmp[sa[0]] = 0
        for pos in range(1, n):
            prev, cur = sa[pos - 1], sa[pos]
            tmp[cur] = tmp[prev] + (
                (rank[prev],
                 rank[prev + k]
                 if prev + k < n else -1)
                < (rank[cur],
                   rank[cur + k]
                   if cur + k < n else -1))
        rank = tmp[:]
        if rank[sa[-1]] == n - 1:
            return sa
        k *= 2


def cyclic_shift_order(ranks):
    n = len(ranks)
    if n == 0:
        return []
    order = list(range(n))
    rank = list(ranks)
    tmp = [0] * n
    k = 1
    while k < n:
        order.sort(key=lambda i: (
            rank[i], rank[(i + k) % n]))
        tmp[order[0]] = 0
        for pos in range(1, n):
            prev, cur = order[pos - 1], order[pos]
            tmp[cur] = tmp[prev] + (
                (rank[prev], rank[(prev + k) % n])
                < (rank[cur], rank[(cur + k) % n]))
        rank = tmp[:]
        if rank[order[-1]] == n - 1:
            break
        k *= 2
    # Ties (periodic rotations) by rotation offset.
    order.sort(key=lambda i: (rank[i], i))
    return order


def mtf_encode(seq, alphabet):
    lst = list(alphabet)
    out = []
    for x in seq:
        idx = lst.index(x)
        out.append(idx)
        if idx:
            lst.pop(idx)
            lst.insert(0, x)
    return out


def runs_of(seq):
    runs = []
    for x in seq:
        if runs and runs[-1][0] == x:
            runs[-1] = (x, runs[-1][1] + 1)
        else:
            runs.append((x, 1))
    return runs


def entropy_bits_counts(counts, total):
    if not total:
        return 0.0
    return -sum((c / total) * math.log2(c / total)
                for c in counts if c)


def bwt_core(seq, sentinel_mode="first",
             mtf_init=None):
    seq = list(seq)
    n = len(seq)
    alphabet = sorted(set(seq), key=symbol_key)
    if sentinel_mode == "none":
        sent = None
        ext = seq
        rank = {x: i for i, x in enumerate(alphabet)}
        order = cyclic_shift_order(
            [rank[x] for x in ext])
        last = [ext[i - 1] for i in order] if n else []
        primary_index = order.index(0) if n else 0
    else:
        sent = sentinel_of(seq)
        ext = seq + [sent]
        if sentinel_mode == "last":
            rank = {x: i for i, x in
                    enumerate(alphabet)}
            rank[sent] = len(alphabet)
        else:
            rank = {sent: 0}
            rank.update({x: i + 1 for i, x in
                         enumerate(alphabet)})
        order = suffix_array([rank[x] for x in ext])
        last = [ext[i - 1] for i in order]
        primary_index = order.index(0)
    m = len(ext)
    runs = runs_of(last)
    if mtf_init is not None:
        mtf_alphabet = list(mtf_init)
    elif sent is not None:
        mtf_alphabet = [sent] + alphabet
    else:
        mtf_alphabet = alphabet
    mtf = mtf_encode(last, mtf_alphabet)
    h_mtf_bits = entropy_bits_counts(
        Counter(mtf).values(), m)
    b_mtf = m * h_mtf_bits
    h_l_bits = entropy_bits_counts(
        Counter(last).values(), m)
    # LF-mapping: F is L sorted by rank order.
    starts = {}
    for pos, x in enumerate(
            sorted(last, key=lambda y: rank[y])):
        starts.setdefault(x, pos)
    seen = Counter()
    lf = []
    for x in last:
        lf.append(starts[x] + seen[x])
        seen[x] += 1
    # LF orbit from the primary row collects L in
    # reverse order; reversing reconstructs ext.
    collected = []
    idx = primary_index
    for _ in range(m):
        collected.append(last[idx])
        idx = lf[idx]
    rebuilt = collected[::-1]
    return {
        "n": n, "m": m, "sentinel": sent,
        "primary_index": primary_index,
        "last": last, "runs": runs,
        "run_count": len(runs), "mtf": mtf,
        "zero_share": ratio(mtf.count(0), m),
        "h_mtf_bits": h_mtf_bits, "b_mtf": b_mtf,
        "per_token": ratio(b_mtf, n),
        "h_l_bits": h_l_bits,
        "b_bwt0": m * h_l_bits, "lf": lf,
        "inverse_ok": rebuilt == ext,
    }


def ppm_core(seq, max_order=2, method="C",
             update_all=True, minus1_v=None):
    """Online PPM coding of seq; see header spec.

    Returns per-token bits/probabilities/coded orders,
    escape counts by order, and final context counts.
    Contexts of order above t are unavailable at token
    t (escape factor 1, counted as escapes); updates
    after coding apply to orders <= t (all orders, or
    only the coding order and lower when update_all is
    False; order -1 then updates all available)."""
    seq = list(seq)
    n = len(seq)
    v_final = len(set(seq))
    v_minus = (v_final if minus1_v is None
               else minus1_v)
    contexts = {o: {} for o in range(max_order + 1)}
    bits = []
    probs = []
    coded = []
    escape_counts = Counter()
    for t, x in enumerate(seq):
        prob = 1.0
        order_coded = None
        for order in range(max_order, -1, -1):
            if order > t:
                escape_counts[order] += 1
                continue
            ctx = tuple(seq[t - order:t]) if order \
                else ()
            counter = contexts[order].get(ctx)
            if not counter:
                escape_counts[order] += 1
                continue
            total = sum(counter.values())
            distinct = len(counter)
            c = counter.get(x, 0)
            if c > 0:
                if method == "A":
                    factor = c / (total + 1)
                elif method == "B":
                    factor = (c - 0.5) / total
                elif method == "D":
                    factor = (2 * c - 1) / (2 * total)
                else:
                    factor = c / (total + distinct)
                prob *= factor
                order_coded = order
                break
            if method == "A":
                factor = 1 / (total + 1)
            elif method in ("B", "D"):
                factor = distinct / (2 * total)
            else:
                factor = distinct / (total + distinct)
            prob *= factor
            escape_counts[order] += 1
        if order_coded is None:
            order_coded = -1
            prob *= (1 / v_minus if v_minus > 0
                     else 1.0)
        probs.append(prob)
        bits.append(-math.log2(prob) if prob > 0
                    else 0.0)
        coded.append(order_coded)
        if update_all or order_coded < 0:
            top = max_order
        else:
            top = order_coded
        for order in range(min(top, t) + 1):
            ctx = tuple(seq[t - order:t]) if order \
                else ()
            counter = contexts[order].setdefault(
                ctx, Counter())
            counter[x] += 1
    return {"bits": bits, "probs": probs,
            "coded": coded,
            "escape_counts": escape_counts,
            "contexts": contexts,
            "total_bits": sum(bits)}


def logaddexp(a, b):
    m = max(a, b)
    return m + math.log(math.exp(a - m)
                        + math.exp(b - m))


def ctw_core(seq, max_depth=2, alpha=0.5,
             prior=0.5, alphabet_v=None):
    """Online context-tree weighting; see header.

    Nodes are contexts (root (), order-1 (x_{t-1},),
    order-2 (x_{t-2}, x_{t-1}), ...); a child of s
    is a+s. Each node keeps successor counts, total,
    KT log P_e and weighted log P_w. Coding x_t
    tentatively adds it along the available path
    root -> ... -> depth min(D, t), recomputes
    log P_w bottom-up, and p_t is exp of the root
    log P_w change; counts then commit.
    """
    seq = list(seq)
    n = len(seq)
    v_final = len(set(seq))
    v_alpha = (v_final if alphabet_v is None
               else alphabet_v)
    nodes = {}
    bits = []
    probs = []
    kt_bits = [[], [], []]

    def node_of(ctx):
        node = nodes.get(ctx)
        if node is None:
            node = {"counts": Counter(), "total": 0,
                    "log_pe": 0.0, "log_pw": 0.0,
                    "sum_child": 0.0}
            nodes[ctx] = node
        return node

    for t, x in enumerate(seq):
        path = [tuple(seq[t - d:t]) if d else ()
                for d in range(min(max_depth, t) + 1)]
        for ctx in path:
            node_of(ctx)
        for d in range(3):
            ctx = (tuple(seq[t - d:t])
                   if d and t >= d else ())
            node = nodes.get(ctx)
            c = node["counts"].get(x, 0) if node else 0
            total = node["total"] if node else 0
            q = ((c + alpha) / (total + alpha * v_alpha)
                 if v_alpha > 0 else 1.0)
            kt_bits[d].append(
                -math.log2(q) if q > 0 else 0.0)
        root_before = nodes[()]["log_pw"]
        for ctx in path:
            node = nodes[ctx]
            if v_alpha > 0:
                node["log_pe"] += math.log(
                    (node["counts"].get(x, 0) + alpha)
                    / (node["total"]
                       + alpha * v_alpha))
        child_old = None
        child_new = None
        for depth in range(len(path) - 1, -1, -1):
            node = nodes[path[depth]]
            old_pw = node["log_pw"]
            if depth == max_depth:
                new_pw = node["log_pe"]
            else:
                if child_old is not None:
                    node["sum_child"] += (
                        child_new - child_old)
                new_pw = logaddexp(
                    math.log(prior) + node["log_pe"],
                    math.log(1 - prior)
                    + node["sum_child"])
            node["log_pw"] = new_pw
            child_old, child_new = old_pw, new_pw
        delta = nodes[()]["log_pw"] - root_before
        probs.append(math.exp(delta))
        bits.append(-delta / math.log(2))
        for ctx in path:
            node = nodes[ctx]
            node["counts"][x] += 1
            node["total"] += 1
    return {"bits": bits, "probs": probs,
            "total_bits": sum(bits), "nodes": nodes,
            "kt_bits": kt_bits}


def node_w_e(node, depth, max_depth=2, prior=0.5):
    if depth == max_depth:
        return 1.0
    return math.exp(math.log(prior) + node["log_pe"]
                    - node["log_pw"])


def repair_core(seq, tie="min_repr",
                count_mode="overlap",
                threshold=2, cap=None):
    seq = list(seq)
    s = [("T", x) for x in seq]
    rules = {}
    rounds = []
    while len(s) > 1:
        if cap is not None and len(rounds) >= cap:
            break
        overlap = Counter()
        first_pos = {}
        for i in range(len(s) - 1):
            pair = (s[i], s[i + 1])
            overlap[pair] += 1
            if pair not in first_pos:
                first_pos[pair] = i
        if count_mode == "nonoverlap":
            counts = {}
            for pair in overlap:
                c = 0
                i = 0
                while i < len(s) - 1:
                    if (s[i], s[i + 1]) == pair:
                        c += 1
                        i += 2
                    else:
                        i += 1
                counts[pair] = c
        else:
            counts = dict(overlap)
        best = max(counts.values())
        if best < threshold:
            break
        cands = [p for p, c in counts.items()
                 if c == best]
        if tie == "max_repr":
            pair = max(cands, key=repr)
        elif tie == "earliest":
            pair = min(cands,
                       key=lambda p: (first_pos[p],
                                      repr(p)))
        else:
            pair = min(cands, key=repr)
        k = len(rules) + 1
        new = ("R", k)
        before = len(s)
        out = []
        repl = 0
        i = 0
        while i < len(s):
            if i < len(s) - 1 and \
                    (s[i], s[i + 1]) == pair:
                out.append(new)
                repl += 1
                i += 2
            else:
                out.append(s[i])
                i += 1
        rules[k] = pair
        s = out
        rounds.append({
            "round": k, "pair": pair,
            "overlap": overlap[pair],
            "count_used": counts[pair],
            "replacements": repl,
            "before": before, "after": len(s)})
    yields = {}
    depths = {}
    for k in sorted(rules):
        a, b = rules[k]
        yields[k] = sum(
            1 if sym[0] == "T" else yields[sym[1]]
            for sym in (a, b))
        depths[k] = 1 + max(
            0 if sym[0] == "T" else depths[sym[1]]
            for sym in (a, b))
    for rd in rounds:
        rd["yield"] = yields[rd["round"]]
    return {"final": s, "rules": rules,
            "rounds": rounds, "yields": yields,
            "depths": depths}


def expand_symbol(sym, rules):
    if sym[0] == "T":
        return [sym[1]]
    a, b = rules[sym[1]]
    return expand_symbol(a, rules) + \
        expand_symbol(b, rules)


def repair_metrics(seq, **kw):
    seq = list(seq)
    n = len(seq)
    v = len(set(seq))
    core = repair_core(seq, **kw)
    r_count = len(core["rules"])
    m = len(core["final"])
    g = m + 2 * r_count
    alphabet = v + r_count
    b_fixed = float(g * ceil_log2(alphabet)) \
        if alphabet > 1 else 0.0
    return {"core": core, "n": n, "v": v,
            "r_count": r_count, "m": m, "g": g,
            "alphabet": alphabet,
            "b_fixed": b_fixed,
            "per_token": ratio(b_fixed, n),
            "g_over_n": ratio(g, n)}


def dmc_core(seq, alpha0=0.5, threshold=4,
             beta=0.5, guard=True, reset=True):
    """Pinned V-ary DMC; see header spec."""
    seq = list(seq)
    v = len(set(seq))

    def new_state(b, total):
        return {"b": b, "e": {}, "C": total,
                "next": {}, "default": 0,
                "tc": {}, "visits": 0}

    states = [new_state(alpha0, v * alpha0)]
    current = 0
    clones = 0
    bits = []
    probs = []
    coded_at = []
    cloned_after = []
    states_after = []
    clones_after = []
    for x in seq:
        st = states[current]
        coded_at.append(current)
        if st["C"] <= 0:
            p = ratio(1, v)
            bits.append(-math.log2(p) if p > 0
                        else 0.0)
            probs.append(p)
            st["visits"] += 1
            st["e"][x] = 1
            st["C"] = 1
        else:
            c = st["e"].get(x, st["b"])
            p = c / st["C"]
            bits.append(-math.log2(p) if p > 0
                        else 0.0)
            probs.append(p)
            st["visits"] += 1
            st["e"][x] = c + 1
            st["C"] += 1
        st["tc"][x] = st["tc"].get(x, 0) + 1
        dest = st["next"].get(x, st["default"])
        dest_visits_before = states[dest]["visits"] \
            - (1 if dest == current else 0)
        cloned = False
        if st["tc"][x] >= threshold and \
                (not guard or dest_visits_before
                 > st["tc"][x]):
            ds = states[dest]
            clone = {
                "b": beta * ds["b"],
                "e": {a: beta * val
                      for a, val in ds["e"].items()},
                "C": beta * ds["C"],
                "next": dict(ds["next"]),
                "default": (len(states)
                            if ds["default"] == dest
                            else ds["default"]),
                "tc": {}, "visits": 0}
            if beta == 0:
                clone["e"] = {}
                clone["C"] = 0.0
            states.append(clone)
            st["next"][x] = len(states) - 1
            if reset:
                st["tc"][x] = 0
            current = len(states) - 1
            clones += 1
            cloned = True
        else:
            current = dest
        cloned_after.append(cloned)
        states_after.append(len(states))
        clones_after.append(clones)
    return {"bits": bits, "probs": probs,
            "total_bits": sum(bits),
            "states": states, "clones": clones,
            "current": current,
            "coded_at": coded_at,
            "cloned_after": cloned_after,
            "states_after": states_after,
            "clones_after": clones_after}


def quantile7(vals, q):
    if not vals:
        return 0.0
    s = sorted(vals)
    if len(s) == 1:
        return float(s[0])
    pos = q * (len(s) - 1)
    lo = math.floor(pos)
    hi = math.ceil(pos)
    if lo == hi:
        return float(s[int(pos)])
    return s[lo] + (s[hi] - s[lo]) * (pos - lo)



def _sorted_syms(syms):
    try:
        return sorted(syms)
    except TypeError:
        return sorted(syms, key=repr)


def _alloc_q(freq, m, alloc="primary"):
    n = sum(freq.values())
    v = len(freq)
    if not v or not n:
        return {}
    if alloc == "pure":
        raw = {x: m * f / n for x, f in freq.items()}
        q = {x: math.floor(raw[x]) for x in freq}
        rem = m - sum(q.values())
        order = sorted(freq, key=lambda x: (
            -(raw[x] - q[x]), -freq[x], repr(x)))
        for x in order[:rem]:
            q[x] += 1
        q = {x: max(1, q[x]) for x in freq}
        while sum(q.values()) > m:
            cand = [x for x in freq if q[x] > 1]
            if not cand:
                break
            x = max(cand, key=lambda y: (q[y], repr(y)))
            q[x] -= 1
        while sum(q.values()) < m:
            order = sorted(freq, key=lambda x: (
                -(raw[x] - math.floor(raw[x])),
                -freq[x], repr(x)))
            for x in order:
                if sum(q.values()) >= m:
                    break
                q[x] += 1
        return q
    q = {x: 1 for x in freq}
    rest = m - v
    if rest <= 0:
        return q
    raw = {x: rest * f / n for x, f in freq.items()}
    base = {x: math.floor(raw[x]) for x in freq}
    for x in freq:
        q[x] += base[x]
    rem = rest - sum(base.values())
    order = sorted(freq, key=lambda x: (
        -(raw[x] - base[x]), -freq[x], repr(x)))
    for x in order[:rem]:
        q[x] += 1
    return q


def rans_core(seq, m=None, alloc="primary",
              alphabet_order="asc", forward=False,
              lower=1 << 23, flush=4):
    seq = list(seq)
    freq = frequencies(seq)
    n, v = len(seq), len(freq)
    if m is None:
        m = 4096 if v <= 4096 else 1
        while m < 2 * v:
            m <<= 1
    elif m < v:
        m = 1
        while m < 2 * v:
            m <<= 1
    mbits = int(math.log2(m)) if m > 0 else 0
    if alphabet_order == "freq":
        alphabet = sorted(freq, key=lambda x: (
            -freq[x], repr(x)))
    else:
        alphabet = _sorted_syms(freq)
    q = _alloc_q(freq, m, alloc) if v else {}
    cum = {}
    run = 0
    for x in alphabet:
        cum[x] = run
        run += q[x]
    ideal = {x: -math.log2(q[x] / m)
             for x in alphabet} if v else {}
    cross = (sum(freq[x] * ideal[x]
                 for x in alphabet) / n if n else 0.0)
    h_q = (-sum((q[x] / m) * math.log2(q[x] / m)
                for x in alphabet) if v else 0.0)
    order_idx = (list(range(n)) if forward
                 else list(range(n - 1, -1, -1)))
    state = lower
    emitted = []
    rows = []
    for pos in order_idx:
        x = seq[pos]
        before = state
        qq, cc = q[x], cum[x]
        x_max = ((lower >> mbits) << 8) * qq
        cnt = 0
        while state >= x_max:
            emitted.append(state & 255)
            state >>= 8
            cnt += 1
        state = ((state // qq) << mbits) + \
            (state % qq) + cc
        rows.append((pos + 1, x, qq, cc, before,
                     cnt, state))
    x_final = state
    e_count = len(emitted)
    if not n:
        total_bits = 0.0
    elif flush is None:
        total_bits = 8 * e_count + math.log2(x_final)
    else:
        total_bits = float(8 * (e_count + flush))
    # Decode check.
    stack = list(emitted)
    dstate = x_final
    decoded = []
    slot_map = [None] * m if v else []
    for x in alphabet:
        for slot in range(cum[x], cum[x] + q[x]):
            slot_map[slot] = x
    ok = True
    for _ in range(n):
        slot = dstate & (m - 1)
        x = slot_map[slot]
        if x is None:
            ok = False
            break
        decoded.append(x)
        dstate = q[x] * (dstate >> mbits) + \
            (slot - cum[x])
        while dstate < lower:
            if not stack:
                ok = False
                break
            dstate = (dstate << 8) | stack.pop()
        if not ok:
            break
    expected = list(reversed(seq)) if forward \
        else list(seq)
    decode_ok = bool(ok and decoded == expected)
    return {"freq": freq, "alphabet": alphabet,
            "q": q, "cum": cum, "m": m,
            "mbits": mbits, "lower": lower,
            "ideal": ideal, "cross": cross,
            "h_q": h_q, "x_final": x_final,
            "emitted": emitted, "e": e_count,
            "total_bits": total_bits, "rows": rows,
            "decode_ok": decode_ok,
            "decode_final": dstate,
            "consumed": e_count - len(stack),
            "decoded": decoded}



def _spread_rank(slot, table_l, r_bits, spread):
    if spread == "bitrev":
        rank = 0
        x = slot
        for _ in range(r_bits):
            rank = (rank << 1) | (x & 1)
            x >>= 1
        return rank
    return (slot * spread) % table_l


def tans_core(seq, table_l=None, alloc="primary",
              alphabet_order="asc", forward=False,
              end_state=None, state_charge=None,
              spread=2654435761):
    seq = list(seq)
    freq = frequencies(seq)
    n, v = len(seq), len(freq)
    if table_l is None:
        table_l = 4096 if v <= 4096 else 1
        while table_l < 2 * v:
            table_l <<= 1
    elif table_l < v:
        table_l = 1
        while table_l < 2 * v:
            table_l <<= 1
    r_bits = int(math.log2(table_l)) \
        if table_l > 0 else 0
    if alphabet_order == "freq":
        alphabet = sorted(freq, key=lambda x: (
            -freq[x], repr(x)))
    else:
        alphabet = _sorted_syms(freq)
    q = _alloc_q(freq, table_l, alloc) if v else {}
    cum = {}
    run = 0
    for x in alphabet:
        cum[x] = run
        run += q[x]
    ideal = {x: -math.log2(q[x] / table_l)
             for x in alphabet} if v else {}
    cross = (sum(freq[x] * ideal[x]
                 for x in alphabet) / n if n else 0.0)
    h_q = (-sum((q[x] / table_l)
                * math.log2(q[x] / table_l)
                for x in alphabet) if v else 0.0)
    ends = [cum[x] + q[x] for x in alphabet]
    slot_symbol = []
    slot_rank = []
    for slot in range(table_l):
        rank = _spread_rank(slot, table_l, r_bits,
                            spread)
        slot_rank.append(rank)
        if not v:
            slot_symbol.append(None)
            continue
        lo, hi = 0, len(ends) - 1
        while lo < hi:
            mid = (lo + hi) // 2
            if rank < ends[mid]:
                hi = mid
            else:
                lo = mid + 1
        slot_symbol.append(alphabet[lo])
    slots_of = {x: [] for x in alphabet}
    slot_j = [0] * table_l
    slot_t = [0] * table_l
    slot_nb = [0] * table_l
    for slot, x in enumerate(slot_symbol):
        if x is None:
            continue
        j = len(slots_of[x])
        slots_of[x].append(slot)
        t = q[x] + j
        slot_j[slot] = j
        slot_t[slot] = t
        slot_nb[slot] = r_bits - (t.bit_length() - 1)
    if end_state is None:
        end_state = table_l
    order_idx = (list(range(n)) if forward
                 else list(range(n - 1, -1, -1)))
    cur = end_state
    emitted = []
    rows = []
    nb_by_pos = [0] * n
    for pos in order_idx:
        x = seq[pos]
        before = cur
        found = None
        for nb in range(r_bits + 1):
            t = cur >> nb
            if q[x] <= t < 2 * q[x] and nb == \
                    r_bits - (t.bit_length() - 1):
                found = (t - q[x], nb, t)
                break
        if found is None:
            raise ValueError("tANS encode state")
        j, nb, t = found
        value = cur - (t << nb)
        slot = slots_of[x][j]
        emitted.append(value)
        nb_by_pos[pos] = nb
        cur = table_l + slot
        rows.append((pos + 1, x, q[x], j, slot, nb,
                     value, before, cur))
    initial = cur
    e_count = sum(nb_by_pos)
    if state_charge is None:
        state_charge = r_bits
    total_bits = float(state_charge + e_count) \
        if n else 0.0
    stack = list(emitted)
    dstate = initial
    decoded = []
    visits = [initial]
    ok = True
    for _ in range(n):
        slot = dstate - table_l
        if not 0 <= slot < table_l:
            ok = False
            break
        x = slot_symbol[slot]
        if x is None:
            ok = False
            break
        decoded.append(x)
        t = slot_t[slot]
        nb = slot_nb[slot]
        value = stack.pop() if stack else 0
        dstate = (t << nb) + value
        visits.append(dstate)
    expected = list(reversed(seq)) if forward \
        else list(seq)
    decode_ok = bool(ok and decoded == expected
                     and dstate == end_state
                     and not stack)
    return {"freq": freq, "alphabet": alphabet,
            "q": q, "cum": cum, "l": table_l,
            "r": r_bits, "ideal": ideal,
            "cross": cross, "h_q": h_q,
            "slot_symbol": slot_symbol,
            "slot_rank": slot_rank,
            "slots_of": slots_of,
            "slot_j": slot_j, "slot_t": slot_t,
            "slot_nb": slot_nb,
            "initial": initial,
            "end_state": end_state,
            "emitted": emitted, "e": e_count,
            "total_bits": total_bits, "rows": rows,
            "nb_by_pos": nb_by_pos,
            "decode_ok": decode_ok,
            "decode_final": dstate,
            "consumed": e_count if decode_ok else 0,
            "decoded": decoded, "visits": visits,
            "spread": spread}


def golomb_params(m):
    b = 0 if m == 1 else (m - 1).bit_length()
    return b, (1 << b) - m


def golomb_length(n, m):
    q, rem = divmod(n, m)
    if m == 1:
        return q + 1
    b, cutoff = golomb_params(m)
    return q + 1 + (b - 1 if rem < cutoff else b)


def golomb_codeword(n, m, unary="zeros_one"):
    q, rem = divmod(n, m)
    if unary == "ones_zero":
        prefix = "1" * q + "0"
    else:
        prefix = "0" * q + "1"
    if m == 1:
        return prefix
    b, cutoff = golomb_params(m)
    if rem < cutoff:
        return prefix + (format(rem, f"0{b - 1}b")
                         if b > 1 else "")
    return prefix + format(rem + cutoff, f"0{b}b")


def rank_order_of(ids, freq, mode="freq_desc"):
    if mode == "id_asc":
        return _sorted_syms(freq)
    if mode == "freq_asc":
        return sorted(freq, key=lambda x: (
            freq[x], repr(x)))
    if mode == "first":
        seen = []
        for x in ids:
            if x not in seen:
                seen.append(x)
        return seen
    if mode == "last":
        last = {}
        for i, x in enumerate(ids):
            last[x] = i
        return sorted(freq, key=lambda x: last[x])
    return sorted(freq, key=lambda x: (
        -freq[x], repr(x)))


def golomb_core(ids, rank_mode="freq_desc",
                fixed_m=None, unary="zeros_one"):
    ids = list(ids)
    freq = frequencies(ids)
    order = rank_order_of(ids, freq, rank_mode)
    ranks = {x: i for i, x in enumerate(order)}
    occ_ranks = [ranks[x] for x in ids]
    if fixed_m is not None:
        m_star = fixed_m
    elif ids:
        m_star = min(range(1, 65), key=lambda m: (
            sum(golomb_length(r, m)
                for r in occ_ranks), m))
    else:
        m_star = 1
    lengths = [golomb_length(r, m_star)
               for r in occ_ranks]
    codewords = {x: golomb_codeword(
        ranks[x], m_star, unary) for x in order}
    bits = "".join(codewords[x] for x in ids)
    # decode
    decoded = []
    pos = 0
    b, cutoff = golomb_params(m_star)
    ok = True
    for _ in ids:
        q = 0
        if unary == "ones_zero":
            while pos < len(bits) and bits[pos] == "1":
                q += 1
                pos += 1
            if pos >= len(bits) or bits[pos] != "0":
                ok = False
                break
            pos += 1
        else:
            while pos < len(bits) and bits[pos] == "0":
                q += 1
                pos += 1
            if pos >= len(bits) or bits[pos] != "1":
                ok = False
                break
            pos += 1
        if m_star == 1:
            rem = 0
        elif b == 1:
            if pos >= len(bits):
                ok = False
                break
            rem = int(bits[pos], 2) - cutoff
            pos += 1
        else:
            if pos + b - 1 > len(bits):
                ok = False
                break
            head = int(bits[pos:pos + b - 1], 2) \
                if b > 1 else 0
            if head < cutoff:
                rem = head
                pos += b - 1
            else:
                if pos + b > len(bits):
                    ok = False
                    break
                rem = int(bits[pos:pos + b], 2) \
                    - cutoff
                pos += b
        decoded.append(q * m_star + rem)
    ok = bool(ok and decoded == occ_ranks
              and pos == len(bits))
    return {"freq": freq, "order": order,
            "ranks": ranks, "occ_ranks": occ_ranks,
            "m": m_star, "lengths": lengths,
            "total": sum(lengths),
            "codewords": codewords,
            "decode_ok": ok, "decoded": decoded,
            "consumed": pos,
            "trailing": len(bits) - pos}


def elias_gamma_len(v):
    return 2 * (v.bit_length() - 1) + 1


def elias_delta_len(v):
    fl = v.bit_length() - 1
    return elias_gamma_len(fl + 1) + fl


def elias_omega_len(v):
    total = 1
    k = v
    while k > 1:
        bits = k.bit_length()
        total += bits
        k = bits - 1
    return total


def fibonacci_len(v):
    a, b = 1, 2
    k = 2
    while b <= v:
        a, b = b, a + b
        k += 1
    return k


def gamma_codeword(v):
    fl = v.bit_length() - 1
    return "0" * fl + format(v, "b")


def delta_codeword(v):
    fl = v.bit_length() - 1
    suffix = (format(v - (1 << fl), f"0{fl}b")
              if fl else "")
    return gamma_codeword(fl + 1) + suffix


def omega_codeword(v):
    groups = []
    k = v
    while k > 1:
        groups.append(format(k, "b"))
        k = len(groups[-1]) - 1
    return "".join(reversed(groups)) + "0"


def fibonacci_codeword(v):
    fibs = [1, 2]
    while fibs[-1] <= v:
        fibs.append(fibs[-1] + fibs[-2])
    fibs = fibs[:-1]
    bits = []
    rest = v
    for f in reversed(fibs):
        if f <= rest:
            bits.append("1")
            rest -= f
        else:
            bits.append("0")
    return "".join(reversed(bits)) + "1"


def unary_codeword(v):
    return "0" * (v - 1) + "1"


ELIAS_CODES = (
    ("delta", delta_codeword, elias_delta_len),
    ("gamma", gamma_codeword, elias_gamma_len),
    ("omega", omega_codeword, elias_omega_len),
    ("fibonacci", fibonacci_codeword,
     fibonacci_len),
    ("unary", unary_codeword, lambda v: v))


def _decode_gamma(bits, pos):
    z = 0
    while pos < len(bits) and bits[pos] == "0":
        z += 1
        pos += 1
    if pos + z + 1 > len(bits):
        return None, pos
    return int(bits[pos:pos + z + 1], 2), pos + z + 1


def _decode_delta(bits, pos):
    head, pos = _decode_gamma(bits, pos)
    if head is None:
        return None, pos
    fl = head - 1
    if pos + fl > len(bits):
        return None, pos
    suffix = int(bits[pos:pos + fl], 2) if fl else 0
    return (1 << fl) + suffix, pos + fl


def _decode_omega(bits, pos):
    value = 1
    while True:
        if pos >= len(bits):
            return None, pos
        bit = bits[pos]
        pos += 1
        if bit == "0":
            return value, pos
        if pos + value > len(bits):
            return None, pos
        group = "1" + bits[pos:pos + value]
        pos += value
        value = int(group, 2)


ELIAS_DECODERS = {"delta": _decode_delta,
                  "gamma": _decode_gamma,
                  "omega": _decode_omega}


def elias_core(ids, rank_mode="freq_desc", offset=0):
    ids = list(ids)
    freq = frequencies(ids)
    order = rank_order_of(ids, freq, rank_mode)
    ranks = {x: i + 1 for i, x in enumerate(order)}
    coded = {x: ranks[x] + offset for x in order}
    totals, codewords, lengths = {}, {}, {}
    for label, cw_fn, len_fn in ELIAS_CODES:
        codewords[label] = {x: cw_fn(coded[x])
                            for x in order}
        lengths[label] = {x: len_fn(coded[x])
                          for x in order}
        totals[label] = sum(lengths[label][x]
                            for x in ids)
    occ_lengths = [lengths["delta"][x] for x in ids]
    decode = {}
    for label in ("delta", "gamma", "omega"):
        bits = "".join(codewords[label][x]
                       for x in ids)
        inv = {coded[x]: x for x in order}
        decoded, pos, ok = [], 0, True
        for _ in ids:
            value, pos = ELIAS_DECODERS[label](
                bits, pos)
            if value is None or value not in inv:
                ok = False
                break
            decoded.append(inv[value])
        ok = bool(ok and decoded == ids
                  and pos == len(bits)
                  == totals[label])
        decode[label] = (ok, pos, len(bits) - pos)
    return {"freq": freq, "order": order,
            "ranks": ranks, "coded": coded,
            "totals": totals, "codewords": codewords,
            "lengths": lengths,
            "occ_lengths": occ_lengths,
            "total": totals["delta"],
            "decode": decode,
            "decode_ok": decode["delta"][0]}



def pm_lengths(freq, limit=10, kind_desc=False,
               sym_desc=False, init_freq_desc=False):
    """(lengths, feasible, limit_used) package-merge.

    Symbol items (weight=f_i, kind=0, key=identifier);
    Q_L symbols sorted (weight asc, identifier asc).
    Level L down to 2: package consecutive pairs of
    Q_level (odd last dropped), package items
    (weight=sum, kind=1, key=creation sequence at
    that level, children=pair); Q_{level-1} merge of
    symbol list and packages sorted (weight asc,
    kind asc, key asc). First 2V-2 items of Q_1;
    l_i recursive occurrence count. V==1 length 1.
    Infeasible V>2^L: feasible False, smallest
    feasible L=ceil(log2 V) used.
    """
    freq = {x: f for x, f in freq.items() if f > 0}
    v = len(freq)
    if not v:
        return {}, True, limit
    feasible = v <= (1 << limit)
    used = limit if feasible else ceil_log2(v)
    if v == 1:
        return {next(iter(freq)): 1}, feasible, used
    asc = _sorted_syms(freq)
    rank = {x: i for i, x in enumerate(asc)}

    def sym_key(x):
        return -rank[x] if sym_desc else rank[x]

    symbols = [(freq[x], 0, sym_key(x), x)
               for x in asc]
    symbols.sort(key=lambda t: (t[0], t[1], t[2]))
    if init_freq_desc:
        queue = sorted(
            symbols,
            key=lambda t: (-t[0], repr(t[3])))
    else:
        queue = list(symbols)
    for _level in range(used, 1, -1):
        packages = []
        for i in range(0, len(queue) - 1, 2):
            a, b = queue[i], queue[i + 1]
            packages.append(
                (a[0] + b[0], 1, len(packages),
                 (a, b)))
        merged = symbols + packages
        merged.sort(key=lambda t: (
            t[0], -t[1] if kind_desc else t[1],
            t[2]))
        queue = merged
    lengths = {x: 0 for x in freq}

    def count(item):
        if item[1] == 0:
            lengths[item[3]] += 1
        else:
            count(item[3][0])
            count(item[3][1])

    for item in queue[:2 * v - 2]:
        count(item)
    return lengths, feasible, used


def pm_core(ids, limit=10, **kw):
    ids = list(ids)
    freq = frequencies(ids)
    lengths, feasible, used = pm_lengths(
        freq, limit, **kw)
    codewords = {}
    if lengths:
        code, prev = 0, 0
        for x, ln in sorted(
                lengths.items(),
                key=lambda kv: (kv[1], repr(kv[0]))):
            code <<= (ln - prev)
            codewords[x] = format(
                code, "b").zfill(ln)
            code += 1
            prev = ln
    if len(freq) == 1:
        codewords = {next(iter(freq)): "0"}
    occ_lengths = [lengths[x] for x in ids]
    total = sum(occ_lengths)
    bits = "".join(codewords[x] for x in ids)
    rev = {c: x for x, c in codewords.items()}
    decoded, pos, ok = [], 0, True
    max_len = max(lengths.values()) if lengths else 0
    while pos < len(bits):
        hit = None
        for end in range(pos + 1,
                         min(len(bits),
                             pos + max_len) + 1):
            if bits[pos:end] in rev:
                hit = bits[pos:end]
                break
        if hit is None:
            ok = False
            break
        decoded.append(rev[hit])
        pos += len(hit)
    ok = bool(ok and decoded == ids
              and pos == len(bits) == total)
    kraft = sum(2.0 ** -l for l in lengths.values())
    return {"freq": freq, "lengths": lengths,
            "codewords": codewords,
            "occ_lengths": occ_lengths,
            "total": total, "feasible": feasible,
            "limit_used": used, "kraft": kraft,
            "decode_ok": ok, "decoded": decoded,
            "consumed": pos,
            "trailing": len(bits) - pos}


NYT_LEAF = "\uffffNYT"


def _ah_tree(counts, distinct, nyt_weight,
             include_nyt, initial_alpha):
    rank = {x: i for i, x in enumerate(distinct)}
    heap = []
    for x in distinct:
        if x in counts or initial_alpha is not None:
            weight = counts.get(x, 0) + (
                initial_alpha or 0.0)
            heap.append((weight, 0, x, rank[x],
                         ("leaf", x)))
    if include_nyt:
        heap.append((nyt_weight, 0, NYT_LEAF,
                     len(distinct),
                     ("leaf", NYT_LEAF)))
    if not heap:
        return None, {}, {}
    heapq.heapify(heap)
    seq = len(distinct) + 1
    while len(heap) > 1:
        w1, h1, m1, _s1, left = heapq.heappop(heap)
        w2, h2, m2, _s2, right = heapq.heappop(heap)
        heapq.heappush(heap, (
            w1 + w2, 1 + max(h1, h2),
            m1 if m1 < m2 else m2, seq,
            ("node", left, right)))
        seq += 1
    root = heap[0][4]
    paths, depths = {}, {}
    stack = [(root, "")]
    while stack:
        node, prefix = stack.pop()
        if node[0] == "leaf":
            paths[node[1]] = prefix
            depths[node[1]] = len(prefix)
        else:
            stack.append((node[1], prefix + "0"))
            stack.append((node[2], prefix + "1"))
    return root, paths, depths


def _ah_decode(seq, bitstring, distinct, width,
               index_list, nyt_weight, retain_nyt,
               initial_alpha):
    counts = {}
    pos = 0
    decoded = []
    v = len(distinct)
    for _ in range(len(seq)):
        include = (retain_nyt
                   or initial_alpha is not None
                   or len(counts) < v)
        root, _paths, _depths = _ah_tree(
            counts, distinct, nyt_weight, include,
            initial_alpha)
        if root is None:
            return False, pos, len(bitstring) - pos
        node = root
        while node[0] != "leaf":
            if pos >= len(bitstring):
                return False, pos, 0
            bit = bitstring[pos]
            pos += 1
            node = node[1] if bit == "0" else node[2]
        if node[1] == NYT_LEAF:
            if width:
                chunk = bitstring[pos:pos + width]
                if len(chunk) < width:
                    return False, pos, 0
                pos += width
                idx = int(chunk, 2)
            else:
                idx = 0
            if idx >= len(index_list):
                return False, pos, len(bitstring) - pos
            symbol = index_list[idx]
        else:
            symbol = node[1]
        decoded.append(symbol)
        counts[symbol] = counts.get(symbol, 0) + 1
    ok = decoded == list(seq) and pos == len(bitstring)
    return ok, pos, len(bitstring) - pos


def ah_core(seq, nyt_weight=1.0, retain_nyt=False,
            index_order="id_asc", width_extra=False,
            update_before=False, initial_alpha=None):
    seq = list(seq)
    distinct = sorted(set(seq))
    v = len(distinct)
    if width_extra:
        width = ceil_log2(v + 1)
    else:
        width = ceil_log2(v)
    if index_order == "first":
        index_list = []
        for x in seq:
            if x not in index_list:
                index_list.append(x)
    else:
        index_list = list(distinct)
    index_of = {x: i for i, x in enumerate(index_list)}
    counts = {}
    rows = []
    bit_parts = []
    attributed = {}
    first_pos = {}
    first_bits = {}
    split = [0, 0, 0]
    new_count = 0
    repeat_count = 0
    cum = 0
    for pos, x in enumerate(seq, 1):
        seen_before = x in counts
        count_before = counts.get(x, 0)
        if update_before:
            counts[x] = count_before + 1
        include = (retain_nyt
                   or initial_alpha is not None
                   or len(counts) < v)
        _root, paths, _depths = _ah_tree(
            counts, distinct, nyt_weight, include,
            initial_alpha)
        if seen_before:
            repeat_count += 1
        else:
            new_count += 1
            first_pos[x] = pos
        if initial_alpha is not None or seen_before \
                or update_before:
            code = paths[x]
            if seen_before:
                split[2] += len(code)
            else:
                split[0] += len(code)
        else:
            nyt_path = paths[NYT_LEAF]
            fixed = format(index_of[x], "b").zfill(
                width) if width else ""
            code = nyt_path + fixed
            split[0] += len(nyt_path)
            split[1] += width
        if not seen_before:
            first_bits[x] = len(code)
        cum += len(code)
        bit_parts.append(code)
        attributed[x] = attributed.get(x, 0) + len(code)
        rows.append((pos, x, seen_before,
                     count_before, code, len(code),
                     cum))
        if not update_before:
            counts[x] = count_before + 1
    bitstring = "".join(bit_parts)
    include_final = (retain_nyt
                     or initial_alpha is not None
                     or len(counts) < v)
    _root, final_paths, final_depths = _ah_tree(
        counts, distinct, nyt_weight, include_final,
        initial_alpha)
    if update_before:
        decode_ok = False
        consumed = 0
        trailing = len(bitstring)
    elif seq:
        decode_ok, consumed, trailing = _ah_decode(
            seq, bitstring, distinct, width,
            index_list, nyt_weight, retain_nyt,
            initial_alpha)
    else:
        decode_ok, consumed, trailing = True, 0, 0
    return {
        "total": cum, "rows": rows,
        "bitstring": bitstring,
        "occ_lengths": [r[5] for r in rows],
        "attributed": attributed,
        "first_pos": first_pos,
        "first_bits": first_bits,
        "split": tuple(split),
        "new_count": new_count,
        "repeat_count": repeat_count,
        "final_paths": final_paths,
        "final_depths": final_depths,
        "decode_ok": decode_ok,
        "consumed": consumed, "trailing": trailing,
        "width": width, "distinct": distinct}


def ah_total_fast(seq):
    seq = list(seq)
    distinct = sorted(set(seq))
    v = len(distinct)
    width = ceil_log2(v)
    rank = {x: i for i, x in enumerate(distinct)}
    counts = {}
    total = 0
    pop = heapq.heappop
    push = heapq.heappush
    heapify = heapq.heapify
    for x in seq:
        nyt = x not in counts
        leaves = [(c, 0, s, rank[s], s == x)
                  for s, c in counts.items()]
        if len(counts) < v:
            leaves.append((1.0, 0, NYT_LEAF, v, nyt))
        heapify(leaves)
        seqn = v + 1
        depth = 0
        while len(leaves) > 1:
            w1, h1, m1, _a, c1 = pop(leaves)
            w2, h2, m2, _b, c2 = pop(leaves)
            contains = c1 or c2
            if contains:
                depth += 1
            push(leaves, (
                w1 + w2,
                1 + (h1 if h1 > h2 else h2),
                m1 if m1 < m2 else m2, seqn,
                contains))
            seqn += 1
        total += depth + (width if nyt else 0)
        counts[x] = counts.get(x, 0) + 1
    return total


def _lzss_best(seq, i, window, max_len,
               overlap, tie_largest):
    # i is 0-based; returns (length, distance)
    n = len(seq)
    best_len, best_d = 0, 0
    max_ell = min(max_len, n - i)
    for d in range(1, min(window, i) + 1):
        ell = 0
        limit = max_ell if overlap else min(
            max_ell, d)
        while ell < limit and \
                seq[i + ell] == seq[i - d + ell]:
            ell += 1
        if ell > best_len or (
                tie_largest and ell == best_len
                and ell > 0):
            best_len, best_d = ell, d
            if best_len == max_ell and \
                    not tie_largest:
                break
    return best_len, best_d


def lzss_core(seq, window=64, max_len=16,
              min_match=2, overlap=True,
              lazy=False, tie_largest=False,
              literal_flag=True,
              match_flag=True,
              literal_order="sorted",
              width_v=None):
    seq = list(seq)
    n = len(seq)
    v = len(set(seq)) if width_v is None \
        else width_v
    width = ceil_log2(v) if v > 1 else 0
    lit_charge = (1 if literal_flag else 0) + width
    dist_bits = ceil_log2(window) \
        if window > 1 else 0
    len_bits = ceil_log2(max_len - min_match + 1) \
        if max_len >= min_match else 0
    tokens = []
    allocated = [0.0] * n
    lit_counts = Counter()
    covered_counts = Counter()
    cum = 0
    i = 0
    while i < n:
        ell, d = _lzss_best(seq, i, window,
                            max_len, overlap,
                            tie_largest)
        emit_literal = ell < min_match
        if lazy and not emit_literal and i + 1 < n:
            ell_next, _d_next = _lzss_best(
                seq, i + 1, window, max_len,
                overlap, tie_largest)
            if ell_next >= ell + 1:
                emit_literal = True
        if emit_literal:
            charge = lit_charge
            cum += charge
            tokens.append((i + 1, "literal",
                           seq[i], 1, charge,
                           cum, (seq[i],)))
            allocated[i] += charge
            lit_counts[seq[i]] += 1
            i += 1
        else:
            charge = ((1 if match_flag else 0)
                      + dist_bits + len_bits)
            cum += charge
            covered = tuple(seq[i:i + ell])
            tokens.append((i + 1, "match", d,
                           ell, charge, cum,
                           covered))
            for j, x in enumerate(covered):
                allocated[i + j] += charge / ell
                covered_counts[x] += 1
            i += ell
    decoded = []
    for _start, kind, arg, ell, _c, _cum, \
            _cov in tokens:
        if kind == "literal":
            decoded.append(arg)
        else:
            for _ in range(ell):
                decoded.append(decoded[-arg])
    ok = decoded == seq
    return {"total": cum, "tokens": tokens,
            "allocated": allocated,
            "lit_counts": lit_counts,
            "covered_counts": covered_counts,
            "decode_ok": ok,
            "covered": len(decoded),
            "trailing": 0}



def _lzw_initial(seq, order):
    freq = frequencies(seq)
    if order == "freq_desc":
        return [x for x, _f in sorted(
            freq.items(),
            key=lambda kv: (-kv[1], repr(kv[0])))]
    if order == "first":
        seen = []
        for x in seq:
            if x not in seen:
                seen.append(x)
        return seen
    return _sorted_syms(freq)


def lzw_decode(codes, initial, offset=0, cap=None,
               cap_mode=None, max_phrase=None):
    dictionary = {offset + i: (x,)
                  for i, x in enumerate(initial)}
    next_code = offset + len(initial)
    out = []
    prev = None
    kwkwk = 0
    ok = True
    for code in codes:
        if prev is None:
            if code not in dictionary:
                ok = False
                break
            cur = dictionary[code]
            out.extend(cur)
            prev = cur
            continue
        if code in dictionary:
            cur = dictionary[code]
        elif code == next_code:
            cur = prev + (prev[0],)
            kwkwk += 1
        else:
            ok = False
            break
        out.extend(cur)
        skip = (max_phrase is not None
                and len(prev) >= max_phrase)
        if not skip:
            if cap is not None and \
                    cap_mode == "freeze" and \
                    next_code >= cap:
                pass
            else:
                dictionary[next_code] = \
                    prev + (cur[0],)
                next_code += 1
                if cap is not None and \
                        cap_mode == "reset" and \
                        next_code >= cap and \
                        cap > len(initial):
                    dictionary = {
                        offset + i: (x,)
                        for i, x in
                        enumerate(initial)}
                    next_code = offset + len(initial)
        prev = cur
    return {"ok": ok, "out": out, "kwkwk": kwkwk,
            "final_size": len(dictionary),
            "next_code": next_code}


def lzw_core(seq, order="sorted", offset=0,
             cap=None, cap_mode=None,
             max_phrase=None,
             width_mode="primary", width_v=None):
    seq = list(seq)
    n = len(seq)
    initial = _lzw_initial(seq, order)
    v = len(initial)
    dictionary = {(x,): offset + i
                  for i, x in enumerate(initial)}
    next_code = offset + v
    raw = []
    additions = []
    if n:
        w = (seq[0],)
        start = 1
        for i in range(1, n):
            c = seq[i]
            if max_phrase is not None and \
                    len(w) >= max_phrase:
                raw.append((start, dictionary[w],
                            w, next_code))
                w = (c,)
                start = i + 1
            elif w + (c,) in dictionary:
                w = w + (c,)
            else:
                raw.append((start, dictionary[w],
                            w, next_code))
                if cap is not None and \
                        cap_mode == "freeze" and \
                        next_code >= cap:
                    pass
                else:
                    phrase = w + (c,)
                    dictionary[phrase] = next_code
                    additions.append(
                        (next_code, phrase,
                         len(phrase), len(raw)))
                    next_code += 1
                    if cap is not None and \
                            cap_mode == "reset" and \
                            next_code >= cap and \
                            cap > v:
                        dictionary = {
                            (x,): offset + j
                            for j, x in
                            enumerate(initial)}
                        next_code = offset + v
                w = (c,)
                start = i + 1
        raw.append((start, dictionary[w], w,
                    next_code))
    final_size = len(dictionary)
    widths = []
    for _start, code, _phrase, next_at in raw:
        if width_mode == "fixed_final":
            width = ceil_log2(max(2, final_size))
        elif width_mode == "fixed_initial":
            vv = v if width_v is None else width_v
            width = max(1, ceil_log2(vv))
        elif width_mode == "code_value":
            width = max(1, code.bit_length())
        elif v <= 1:
            width = 1
        elif offset:
            width = max(1, ceil_log2(next_at + 1))
        else:
            width = max(1, ceil_log2(next_at))
        widths.append(width)
    emissions = []
    allocated = [0.0] * n
    contain_counts = Counter()
    multi_counts = Counter()
    cum = 0
    for idx, ((start, code, phrase, next_at),
              width) in enumerate(
                  zip(raw, widths), 1):
        cum += width
        emissions.append(
            (idx, start, code, phrase,
             len(phrase), width, cum, next_at))
        for j, x in enumerate(phrase):
            allocated[start - 1 + j] += \
                width / len(phrase)
            if len(phrase) > 1:
                multi_counts[x] += 1
        for x in set(phrase):
            contain_counts[x] += 1
    dec = lzw_decode(
        [e[2] for e in emissions], initial,
        offset=offset, cap=cap, cap_mode=cap_mode,
        max_phrase=max_phrase)
    return {"total": cum, "emissions": emissions,
            "additions": additions,
            "allocated": allocated,
            "contain_counts": contain_counts,
            "multi_counts": multi_counts,
            "final_size": final_size,
            "final_next_code": next_code,
            "decode_ok": dec["ok"]
            and dec["out"] == seq,
            "covered": len(dec["out"]),
            "trailing": 0, "kwkwk": dec["kwkwk"],
            "decoder_final_size":
                dec["final_size"]}



def _pm_lengths_ordered(freq, alphabet, limit=15):
    used = [x for x in alphabet if freq.get(x, 0) > 0]
    lengths = {x: 0 for x in alphabet}
    m = len(used)
    if not m:
        return lengths
    if m == 1:
        lengths[used[0]] = 1
        return lengths
    feasible = m <= (1 << limit)
    used_limit = limit if feasible else ceil_log2(m)
    order = {x: i for i, x in enumerate(alphabet)}
    symbols = sorted(
        [(freq[x], 0, order[x], x) for x in used],
        key=lambda t: (t[0], t[1], t[2]))
    queue = list(symbols)
    for _level in range(used_limit, 1, -1):
        packages = []
        for i in range(0, len(queue) - 1, 2):
            a, b = queue[i], queue[i + 1]
            packages.append(
                (a[0] + b[0], 1, len(packages),
                 (a, b)))
        queue = sorted(
            symbols + packages,
            key=lambda t: (t[0], t[1], t[2]))

    def count(item):
        if item[1] == 0:
            lengths[item[3]] += 1
        else:
            count(item[3][0])
            count(item[3][1])

    for item in queue[:2 * m - 2]:
        count(item)
    return lengths


def _canonical(lengths, alphabet):
    codes = {}
    code, prev = 0, 0
    for x in sorted(
            (x for x in alphabet
             if lengths.get(x, 0) > 0),
            key=lambda x: (lengths[x],
                           alphabet.index(x))):
        ln = lengths[x]
        code <<= (ln - prev)
        codes[x] = format(code, "b").zfill(ln)
        code += 1
        prev = ln
    return codes


def deflate_core(seq, window=64, max_len=16,
                 min_match=2, overlap=True,
                 lazy=False, tie_largest=False,
                 header_mode="primary",
                 entry_width=4, max_code=15,
                 fixed_ll=False, fixed_dist=False,
                 combined=False,
                 literal_only=False,
                 header_ll_entries=None):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    raw = []
    i = 0
    while i < n:
        if literal_only:
            raw.append((i + 1, "literal", seq[i], 1))
            i += 1
            continue
        ell, d = _lzss_best(seq, i, window, max_len,
                            overlap, tie_largest)
        emit_literal = ell < min_match
        if lazy and not emit_literal and i + 1 < n:
            ell_next, _dn = _lzss_best(
                seq, i + 1, window, max_len,
                overlap, tie_largest)
            if ell_next >= ell + 1:
                emit_literal = True
        if emit_literal:
            raw.append((i + 1, "literal", seq[i], 1))
            i += 1
        else:
            raw.append((i + 1, "match", d, ell))
            i += ell
    len_syms = [("len", ell) for ell in
                range(min_match, max_len + 1)]
    ll_alphabet = distinct + len_syms + [("eob",)]
    dist_alphabet = list(range(1, window + 1))
    ll_freq = Counter()
    dist_freq = Counter()
    for _s, kind, arg, ell in raw:
        if kind == "literal":
            ll_freq[arg] += 1
        else:
            ll_freq[("len", ell)] += 1
            dist_freq[arg] += 1
    ll_freq[("eob",)] += 1
    if combined:
        alphabet = (distinct + len_syms
                    + [("dist", d)
                       for d in dist_alphabet]
                    + [("eob",)])
        freq = Counter(ll_freq)
        for d, c in dist_freq.items():
            freq[("dist", d)] += c
        lengths = _pm_lengths_ordered(
            freq, alphabet, max_code)
        ll_lengths = {x: lengths[x]
                      for x in ll_alphabet}
        dist_lengths = {d: lengths[("dist", d)]
                        for d in dist_alphabet}
        codes = _canonical(lengths, alphabet)
        ll_codes = {x: codes[x] for x in ll_alphabet
                    if x in codes}
        dist_codes = {d: codes[("dist", d)]
                      for d in dist_alphabet
                      if ("dist", d) in codes}
    else:
        if fixed_ll:
            w_ll = ceil_log2(v + 16) if v + 16 > 1 else 1
            ll_lengths = {x: w_ll
                          for x in ll_alphabet}
        else:
            ll_lengths = _pm_lengths_ordered(
                ll_freq, ll_alphabet, max_code)
        if fixed_dist:
            dist_lengths = {d: 6
                            for d in dist_alphabet}
        else:
            dist_lengths = _pm_lengths_ordered(
                dist_freq, dist_alphabet, max_code)
        ll_codes = _canonical(ll_lengths, ll_alphabet)
        dist_codes = _canonical(
            dist_lengths, dist_alphabet)
    if header_mode == "excluded":
        header = 0
    elif header_mode == "three_only":
        header = 3
    elif combined:
        header = 3 + entry_width * len(alphabet)
    else:
        ll_entries = (len(ll_alphabet)
                      if header_ll_entries is None
                      else header_ll_entries)
        header = (3 + entry_width * ll_entries
                  + entry_width * window)
    tokens = []
    allocated = [0.0] * n
    lit_counts = Counter()
    covered_counts = Counter()
    covering_counts = Counter()
    payload = 0
    bits_parts = []
    for idx, (start, kind, arg, ell) in enumerate(
            raw, 1):
        if kind == "literal":
            ll_len = ll_lengths[arg]
            d_len = 0
            charge = ll_len
            shown = arg
            bits_parts.append(ll_codes[arg])
            lit_counts[arg] += 1
            covering_counts[arg] += 1
        else:
            ll_len = ll_lengths[("len", ell)]
            d_len = dist_lengths[arg]
            charge = ll_len + d_len
            shown = (ell, arg)
            bits_parts.append(
                ll_codes[("len", ell)])
            bits_parts.append(dist_codes[arg])
            for x in set(seq[start - 1:
                             start - 1 + ell]):
                covering_counts[x] += 1
            for x in seq[start - 1:start - 1 + ell]:
                covered_counts[x] += 1
        payload += charge
        tokens.append((idx, start, kind, shown,
                       ll_len, d_len, charge,
                       payload))
        for j in range(ell):
            allocated[start - 1 + j] += charge / ell
    eob_len = ll_lengths[("eob",)]
    payload += eob_len
    if n:
        share = (header + eob_len) / n
        allocated = [x + share for x in allocated]
    bits_parts.append(ll_codes[("eob",)])
    bits = "".join(bits_parts)
    # Huffman-decode payload symbol sequence.
    rev_ll = {c: x for x, c in ll_codes.items()}
    rev_dist = {c: x for x, c in dist_codes.items()}
    max_ll = max((len(c) for c in rev_ll),
                 default=0)
    max_d = max((len(c) for c in rev_dist),
                default=0)
    decoded = []
    pos = 0
    ok = True
    trailing = 0
    while True:
        hit = None
        for end in range(pos + 1,
                         min(len(bits),
                             pos + max_ll) + 1):
            if bits[pos:end] in rev_ll:
                hit = bits[pos:end]
                break
        if hit is None:
            ok = False
            break
        pos += len(hit)
        sym = rev_ll[hit]
        if sym == ("eob",):
            trailing = len(bits) - pos
            break
        if isinstance(sym, tuple) and sym[0] == "len":
            ell = sym[1]
            hit_d = None
            for end in range(pos + 1,
                             min(len(bits),
                                 pos + max_d) + 1):
                if bits[pos:end] in rev_dist:
                    hit_d = bits[pos:end]
                    break
            if hit_d is None:
                ok = False
                break
            pos += len(hit_d)
            d = rev_dist[hit_d]
            if d > len(decoded):
                ok = False
                break
            for _ in range(ell):
                decoded.append(decoded[-d])
        else:
            decoded.append(sym)
    ok = bool(ok and decoded == seq
              and pos == payload == len(bits)
              and trailing == 0)
    return {"total": header + payload,
            "header": header, "payload": payload,
            "tokens": tokens, "raw": raw,
            "allocated": allocated,
            "lit_counts": lit_counts,
            "covered_counts": covered_counts,
            "covering_counts": covering_counts,
            "ll_alphabet": ll_alphabet,
            "dist_alphabet": dist_alphabet,
            "ll_freq": ll_freq,
            "dist_freq": dist_freq,
            "ll_lengths": ll_lengths,
            "dist_lengths": dist_lengths,
            "eob_len": eob_len,
            "decode_ok": ok,
            "covered": len(decoded),
            "consumed": pos,
            "trailing": trailing}



def _brotli_context(seq, pos, first_literal,
                    mode):
    # pos is 0-based position of the literal.
    if mode == "single":
        return 0
    if first_literal:
        base = 0
    else:
        prev = seq[pos - 1] if pos > 0 else ""
        if isinstance(prev, str) and \
                prev.startswith("_"):
            base = 1
        elif isinstance(prev, str) and prev[:1] \
                .isupper():
            base = 2
        else:
            base = 3
    if mode == "primary":
        return base
    if mode == "two":
        if first_literal:
            return 0
        return 1 if base in (1, 2) else 2
    if mode == "eight":
        return 2 * base + (pos % 2)
    raise ValueError(mode)


def _brotli_n_contexts(mode):
    return {"primary": 4, "single": 1,
            "two": 3, "eight": 8}[mode]


def brotli_core(seq, window=128, max_len=24,
                min_match=2, overlap=True,
                lazy=False, tie_largest=False,
                context_mode="primary",
                ring_size=4, entry_width=4,
                header_mode="primary",
                max_code=15, literal_only=False):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    raw = []
    i = 0
    while i < n:
        if literal_only:
            raw.append((i + 1, "literal", seq[i], 1))
            i += 1
            continue
        ell, d = _lzss_best(seq, i, window, max_len,
                            overlap, tie_largest)
        emit_literal = ell < min_match
        if lazy and not emit_literal and i + 1 < n:
            ell_next, _dn = _lzss_best(
                seq, i + 1, window, max_len,
                overlap, tie_largest)
            if ell_next >= ell + 1:
                emit_literal = True
        if emit_literal:
            raw.append((i + 1, "literal", seq[i], 1))
            i += 1
        else:
            raw.append((i + 1, "match", d, ell))
            i += ell
    # Group into insert-and-copy commands.
    commands_raw = []
    pending = []
    for start, kind, arg, ell in raw:
        if kind == "literal":
            pending.append((start, arg))
        else:
            start_cmd = pending[0][0] if pending \
                else start
            commands_raw.append(
                (start_cmd, list(pending), ell, arg))
            pending = []
    if pending:
        commands_raw.append(
            (pending[0][0], list(pending), 0, 0))
    n_ctx = _brotli_n_contexts(context_mode)
    lit_freq = [Counter() for _ in range(n_ctx)]
    lit_contexts = {}
    first_literal = True
    for _start, lits, _ell, _d in commands_raw:
        for pos1, sym in lits:
            ctx = _brotli_context(
                seq, pos1 - 1, first_literal,
                context_mode)
            first_literal = False
            lit_contexts[pos1] = ctx
            lit_freq[ctx][sym] += 1
    lit_lengths = [
        _pm_lengths_ordered(
            lit_freq[c], distinct,
            64 if max_code is None else max_code)
        for c in range(n_ctx)]
    lit_codes = [_canonical(lit_lengths[c], distinct)
                 for c in range(n_ctx)]
    cmd_pairs = sorted({(len(lits), ell)
                        for _s, lits, ell, _d
                        in commands_raw})
    cmd_alphabet = cmd_pairs + [("eob",)]
    cmd_freq = Counter()
    for _s, lits, ell, _d in commands_raw:
        cmd_freq[(len(lits), ell)] += 1
    cmd_freq[("eob",)] += 1
    cmd_lengths = _pm_lengths_ordered(
        cmd_freq, cmd_alphabet,
        64 if max_code is None else max_code)
    cmd_codes = _canonical(cmd_lengths, cmd_alphabet)
    # Distance symbols via last-distinct ring.
    dist_alphabet = ([("short", k)
                      for k in range(ring_size)]
                     + [("dist", d)
                        for d in range(1, window + 1)])
    dist_freq = Counter()
    ring = []
    ring_hits = [0] * ring_size
    explicit = 0
    cmd_dist_sym = []
    for _s, _lits, ell, d in commands_raw:
        if not ell:
            cmd_dist_sym.append(None)
            continue
        if ring_size and d in ring:
            slot = ring.index(d)
            sym = ("short", slot)
            ring_hits[slot] += 1
        else:
            sym = ("dist", d)
            explicit += 1
        dist_freq[sym] += 1
        cmd_dist_sym.append(sym)
        if ring_size:
            ring = [d] + [x for x in ring if x != d]
            ring = ring[:ring_size]
    dist_lengths = _pm_lengths_ordered(
        dist_freq, dist_alphabet,
        64 if max_code is None else max_code)
    dist_codes = _canonical(dist_lengths,
                            dist_alphabet)
    if header_mode == "excluded":
        header = 0
    else:
        header = (6 + 2 + entry_width * (
            n_ctx * v + len(cmd_alphabet)
            + len(dist_alphabet))
            + 10 * (len(cmd_alphabet) - 1))
    commands = []
    allocated = [0.0] * n
    lit_counts = Counter()
    covered_counts = Counter()
    covering_counts = Counter()
    payload = 0
    bits_parts = []
    for idx, (start, lits, ell, d) in enumerate(
            commands_raw, 1):
        pair = (len(lits), ell)
        cmd_len = cmd_lengths[pair]
        bits_parts.append(cmd_codes[pair])
        lit_lens = []
        contexts = []
        for pos1, sym in lits:
            ctx = lit_contexts[pos1]
            contexts.append(ctx)
            ln = lit_lengths[ctx][sym]
            lit_lens.append(ln)
            bits_parts.append(lit_codes[ctx][sym])
            allocated[pos1 - 1] += ln
            lit_counts[sym] += 1
        dist_len = 0
        if ell:
            sym_d = cmd_dist_sym[idx - 1]
            dist_len = dist_lengths[sym_d]
            bits_parts.append(dist_codes[sym_d])
            copy_start = start + len(lits)
            for j in range(ell):
                allocated[copy_start - 1 + j] += \
                    (cmd_len + dist_len) / ell
                covered_counts[
                    seq[copy_start - 1 + j]] += 1
        charge = cmd_len + sum(lit_lens) + dist_len
        payload += charge
        commands.append(
            (idx, start, len(lits), ell, d,
             tuple(contexts), cmd_len, dist_len,
             tuple(lit_lens), sum(lit_lens),
             charge, payload))
        covered_syms = [sym for _p, sym in lits]
        if ell:
            cs = start + len(lits)
            covered_syms += seq[cs - 1:cs - 1 + ell]
        for x in set(covered_syms):
            covering_counts[x] += 1
    eob_len = cmd_lengths[("eob",)]
    payload += eob_len
    bits_parts.append(cmd_codes[("eob",)])
    bits = "".join(bits_parts)
    # Huffman-decode payload.
    rev_cmd = {c: x for x, c in cmd_codes.items()}
    rev_lit = [{c: x for x, c in codes.items()}
               for codes in lit_codes]
    rev_dist = {c: x for x, c in dist_codes.items()}
    max_cmd = max((len(c) for c in rev_cmd),
                  default=0)
    max_lit = [max((len(c) for c in rev),
                   default=0) for rev in rev_lit]
    max_dist = max((len(c) for c in rev_dist),
                   default=0)

    def read_sym(rev, pos, maxlen):
        for end in range(pos + 1,
                         min(len(bits),
                             pos + maxlen) + 1):
            if bits[pos:end] in rev:
                return rev[bits[pos:end]], end
        return None, pos

    decoded = []
    pos = 0
    ok = True
    trailing = 0
    dec_ring = []
    dec_first_literal = True
    while True:
        sym, pos2 = read_sym(rev_cmd, pos, max_cmd)
        if sym is None:
            ok = False
            break
        pos = pos2
        if sym == ("eob",):
            trailing = len(bits) - pos
            break
        ins, ell = sym
        for _ in range(ins):
            # Context from preceding decoded symbol.
            if context_mode == "single":
                ctx = 0
            elif dec_first_literal:
                base = 0
                ctx = (2 * base
                       + (len(decoded) % 2)
                       if context_mode == "eight"
                       else base)
            else:
                prev = decoded[-1]
                if isinstance(prev, str) and \
                        prev.startswith("_"):
                    base = 1
                elif isinstance(prev, str) and \
                        prev[:1].isupper():
                    base = 2
                else:
                    base = 3
                if context_mode == "primary":
                    ctx = base
                elif context_mode == "two":
                    ctx = 1 if base in (1, 2) else 2
                else:
                    ctx = 2 * base + (len(decoded) % 2)
            dec_first_literal = False
            lit, pos2 = read_sym(
                rev_lit[ctx], pos, max_lit[ctx])
            if lit is None:
                ok = False
                break
            pos = pos2
            decoded.append(lit)
        if not ok:
            break
        if ell:
            dsym, pos2 = read_sym(
                rev_dist, pos, max_dist)
            if dsym is None:
                ok = False
                break
            pos = pos2
            if dsym[0] == "short":
                if dsym[1] >= len(dec_ring):
                    ok = False
                    break
                d = dec_ring[dsym[1]]
            else:
                d = dsym[1]
            if d > len(decoded):
                ok = False
                break
            for _ in range(ell):
                decoded.append(decoded[-d])
            if ring_size:
                dec_ring = [d] + [x for x in dec_ring
                                  if x != d]
                dec_ring = dec_ring[:ring_size]
    ok = bool(ok and decoded == seq
              and pos == payload == len(bits)
              and trailing == 0)
    return {"total": header + payload,
            "header": header, "payload": payload,
            "commands": commands, "raw": raw,
            "allocated": allocated,
            "lit_counts": lit_counts,
            "covered_counts": covered_counts,
            "covering_counts": covering_counts,
            "distinct": distinct,
            "lit_freq": lit_freq,
            "lit_lengths": lit_lengths,
            "cmd_alphabet": cmd_alphabet,
            "cmd_freq": cmd_freq,
            "cmd_lengths": cmd_lengths,
            "dist_alphabet": dist_alphabet,
            "dist_freq": dist_freq,
            "dist_lengths": dist_lengths,
            "lit_contexts": lit_contexts,
            "ring_final": tuple(ring),
            "ring_hits": tuple(ring_hits),
            "explicit": explicit,
            "eob_len": eob_len,
            "decode_ok": ok,
            "covered": len(decoded),
            "consumed": pos,
            "trailing": trailing}



def _fse_alloc(weights, alphabet, table_l):
    # q_i >= 1 largest-remainder as previously
    # pinned: one each, remaining table_l - V by
    # largest remainder of rest * w_i / sum(w),
    # ties fractional part desc, weight desc,
    # identifier asc (repr).
    v = len(alphabet)
    if not v:
        return {}
    q = {x: 1 for x in alphabet}
    rest = table_l - v
    total_w = sum(weights.get(x, 0) for x in alphabet)
    if rest <= 0 or total_w <= 0:
        return q
    raw = {x: rest * weights.get(x, 0) / total_w
           for x in alphabet}
    base = {x: math.floor(raw[x]) for x in alphabet}
    for x in alphabet:
        q[x] += base[x]
    rem = rest - sum(base.values())
    order = sorted(alphabet, key=lambda x: (
        -(raw[x] - base[x]),
        -weights.get(x, 0), repr(x)))
    for x in order[:rem]:
        q[x] += 1
    return q


def zstd_core(seq, window=128, max_len=24,
              min_match=3, overlap=True,
              lazy=False, tie_largest=False,
              ring_size=3, fse_l=4096,
              literal_mode="fse", entry_width=4,
              header_mode="primary",
              max_code=15, literal_only=False):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    raw = []
    i = 0
    while i < n:
        if literal_only:
            raw.append((i + 1, "literal", seq[i], 1))
            i += 1
            continue
        ell, d = _lzss_best(seq, i, window, max_len,
                            overlap, tie_largest)
        emit_literal = ell < min_match
        if lazy and not emit_literal and i + 1 < n:
            ell_next, _dn = _lzss_best(
                seq, i + 1, window, max_len,
                overlap, tie_largest)
            if ell_next >= ell + 1:
                emit_literal = True
        if emit_literal:
            raw.append((i + 1, "literal", seq[i], 1))
            i += 1
        else:
            raw.append((i + 1, "match", d, ell))
            i += ell
    # Group into sequences: literal run + one match,
    # final literals-only tail if literals remain.
    seqs_raw = []
    pending = []
    for start, kind, arg, ell in raw:
        if kind == "literal":
            pending.append((start, arg))
        else:
            start_seq = pending[0][0] if pending \
                else start
            seqs_raw.append(
                (start_seq, list(pending), ell, arg))
            pending = []
    if pending:
        seqs_raw.append(
            (pending[0][0], list(pending), 0, 0))
    lit_positions = []
    lit_symbols = []
    for _s, lits, _ell, _d in seqs_raw:
        for pos1, sym in lits:
            lit_positions.append(pos1)
            lit_symbols.append(sym)
    lit_n = len(lit_symbols)
    lit_freq = Counter(lit_symbols)
    # Literal section.
    table_l = fse_l
    while table_l < max(2, v):
        table_l <<= 1
    r_bits = int(math.log2(table_l))
    q = _fse_alloc(lit_freq, distinct, table_l)
    cum = {}
    run = 0
    for x in distinct:
        cum[x] = run
        run += q[x]
    ideal = {x: -math.log2(q[x] / table_l)
             for x in distinct}
    nb_by_pos = {}
    if literal_mode == "huffman":
        lit_lengths = _pm_lengths_ordered(
            lit_freq, distinct,
            64 if max_code is None else max_code)
        for pos1, sym in zip(lit_positions,
                             lit_symbols):
            nb_by_pos[pos1] = lit_lengths[sym]
        renorm_bits = sum(nb_by_pos.values())
        final_bits = 0
        lit_bits = renorm_bits
        fse_decoded = list(lit_symbols)
        fse_ok = True
    else:
        lit_lengths = {x: 0 for x in distinct}
        ends = [cum[x] + q[x] for x in distinct]
        slot_symbol = []
        for slot in range(table_l):
            rank = (slot * 2654435761) % table_l
            lo, hi = 0, len(ends) - 1
            while lo < hi:
                mid = (lo + hi) // 2
                if rank < ends[mid]:
                    hi = mid
                else:
                    lo = mid + 1
            slot_symbol.append(
                distinct[lo] if distinct else None)
        slots_of = {x: [] for x in distinct}
        slot_j = [0] * table_l
        slot_t = [0] * table_l
        slot_nb = [0] * table_l
        for slot, x in enumerate(slot_symbol):
            if x is None:
                continue
            j = len(slots_of[x])
            slots_of[x].append(slot)
            t = q[x] + j
            slot_j[slot] = j
            slot_t[slot] = t
            slot_nb[slot] = r_bits - \
                (t.bit_length() - 1)
        cur = table_l
        emitted = []
        for idx in range(lit_n - 1, -1, -1):
            x = lit_symbols[idx]
            found = None
            for nb in range(r_bits + 1):
                t = cur >> nb
                if q[x] <= t < 2 * q[x] and nb == \
                        r_bits - (t.bit_length() - 1):
                    found = (t - q[x], nb, t)
                    break
            if found is None:
                raise ValueError("FSE encode state")
            j, nb, t = found
            emitted.append(cur - (t << nb))
            nb_by_pos[lit_positions[idx]] = nb
            cur = table_l + slots_of[x][j]
        initial = cur
        renorm_bits = sum(nb_by_pos.values())
        final_bits = r_bits if lit_n else 0
        lit_bits = renorm_bits + final_bits
        stack = list(emitted)
        dstate = initial
        fse_decoded = []
        fse_ok = True
        for _ in range(lit_n):
            slot = dstate - table_l
            if not 0 <= slot < table_l:
                fse_ok = False
                break
            x = slot_symbol[slot]
            if x is None:
                fse_ok = False
                break
            fse_decoded.append(x)
            t = slot_t[slot]
            nb = slot_nb[slot]
            value = stack.pop() if stack else 0
            dstate = (t << nb) + value
        fse_ok = bool(fse_ok
                      and fse_decoded == lit_symbols
                      and dstate == table_l
                      and not stack)
    # Sequence alphabets.
    ll_values = sorted({len(lits)
                        for _s, lits, _e, _d
                        in seqs_raw})
    ll_alphabet = ll_values + [("eob",)]
    ll_freq = Counter(len(lits)
                      for _s, lits, _e, _d
                      in seqs_raw)
    ll_freq[("eob",)] += 1
    ml_alphabet = sorted({ell for _s, _l, ell, _d
                          in seqs_raw if ell})
    ml_freq = Counter(ell for _s, _l, ell, _d
                      in seqs_raw if ell)
    ring = []
    ring_hits = [0] * ring_size
    explicit = 0
    repeat_n = 0
    seq_of_sym = []
    for _s, _lits, ell, d in seqs_raw:
        if not ell:
            seq_of_sym.append(None)
            continue
        if ring_size and d in ring:
            slot = ring.index(d)
            sym = ("R", slot + 1)
            ring_hits[slot] += 1
            repeat_n += 1
        else:
            sym = ("OF", d)
            explicit += 1
        seq_of_sym.append(sym)
        if ring_size:
            ring = [d] + [x for x in ring if x != d]
            ring = ring[:ring_size]
    of_present = {s for s in seq_of_sym if s}
    of_alphabet = ([("R", k + 1)
                    for k in range(ring_size)
                    if ("R", k + 1) in of_present]
                   + sorted(
                       (s for s in of_present
                        if s[0] == "OF"),
                       key=lambda s: s[1]))
    of_freq = Counter(s for s in seq_of_sym if s)
    limit = 64 if max_code is None else max_code
    ll_lengths = _pm_lengths_ordered(
        ll_freq, ll_alphabet, limit)
    ml_lengths = _pm_lengths_ordered(
        ml_freq, ml_alphabet, limit)
    of_lengths = _pm_lengths_ordered(
        of_freq, of_alphabet, limit)
    ll_codes = _canonical(ll_lengths, ll_alphabet)
    ml_codes = _canonical(ml_lengths, ml_alphabet)
    of_codes = _canonical(of_lengths, of_alphabet)
    explicit_distinct = sum(
        1 for s in of_alphabet if s[0] == "OF")
    if header_mode == "excluded":
        header = 0
    else:
        header = (8 + entry_width * (
            v + len(ll_alphabet) + len(ml_alphabet)
            + len(of_alphabet))
            + 6 * (len(ll_values) + len(ml_alphabet))
            + 8 * explicit_distinct)
    sequences = []
    allocated = [0.0] * n
    covered_counts = Counter()
    covering_counts = Counter()
    seq_bits = 0
    cumulative = 0
    bits_parts = []
    final_share = ratio(final_bits, lit_n)
    for idx, (start, lits, ell, d) in enumerate(
            seqs_raw, 1):
        ll = len(lits)
        ll_len = ll_lengths[ll]
        ml_len = ml_lengths[ell] if ell else 0
        of_sym = seq_of_sym[idx - 1]
        of_len = of_lengths[of_sym] if ell else 0
        lit_nb = sum(nb_by_pos[pos1]
                     for pos1, _sym in lits)
        for pos1, _sym in lits:
            allocated[pos1 - 1] += \
                nb_by_pos[pos1] + final_share
        if ell:
            copy_start = start + ll
            for j in range(ell):
                allocated[copy_start - 1 + j] += \
                    (ll_len + ml_len + of_len) / ell
                covered_counts[
                    seq[copy_start - 1 + j]] += 1
        charge = lit_nb + ll_len + ml_len + of_len
        cumulative += charge
        seq_bits += ll_len + ml_len + of_len
        bits_parts.append(ll_codes[ll])
        if ell:
            bits_parts.append(ml_codes[ell])
            bits_parts.append(of_codes[of_sym])
        code_label = (of_sym[0] + str(of_sym[1])
                      if of_sym and of_sym[0] == "R"
                      else d)
        sequences.append(
            (idx, start, ll, ell, d, code_label,
             lit_nb, ll_len, ml_len, of_len,
             charge, cumulative))
        covered_syms = [sym for _p, sym in lits]
        if ell:
            cs = start + ll
            covered_syms += seq[cs - 1:cs - 1 + ell]
        for x in set(covered_syms):
            covering_counts[x] += 1
    eob_len = ll_lengths[("eob",)]
    seq_bits += eob_len
    bits_parts.append(ll_codes[("eob",)])
    bits = "".join(bits_parts)
    payload = lit_bits + seq_bits
    # Sequence-section decode (N and literal queue
    # known; tail recognised when literals complete
    # N, then EOB must follow).
    rev_ll = {c: x for x, c in ll_codes.items()}
    rev_ml = {c: x for x, c in ml_codes.items()}
    rev_of = {c: x for x, c in of_codes.items()}

    def read_sym(rev, pos):
        maxlen = max((len(c) for c in rev), default=0)
        for end in range(pos + 1,
                         min(len(bits), pos + maxlen)
                         + 1):
            if bits[pos:end] in rev:
                return rev[bits[pos:end]], end
        return None, pos

    decoded = []
    lit_queue = list(fse_decoded)
    pos = 0
    ok = fse_ok
    dec_ring = []
    while ok:
        sym, pos2 = read_sym(rev_ll, pos)
        if sym is None:
            ok = False
            break
        pos = pos2
        if sym == ("eob",):
            break
        ll = sym
        if ll > len(lit_queue):
            ok = False
            break
        decoded.extend(lit_queue[:ll])
        lit_queue = lit_queue[ll:]
        if len(decoded) == n:
            continue
        if len(decoded) > n:
            ok = False
            break
        ml, pos2 = read_sym(rev_ml, pos)
        if ml is None:
            ok = False
            break
        pos = pos2
        of_sym, pos2 = read_sym(rev_of, pos)
        if of_sym is None:
            ok = False
            break
        pos = pos2
        if of_sym[0] == "R":
            if of_sym[1] - 1 >= len(dec_ring):
                ok = False
                break
            d = dec_ring[of_sym[1] - 1]
        else:
            d = of_sym[1]
        if d > len(decoded) or not d:
            ok = False
            break
        for _ in range(ml):
            decoded.append(decoded[-d])
        if ring_size:
            dec_ring = [d] + [x for x in dec_ring
                              if x != d]
            dec_ring = dec_ring[:ring_size]
    trailing = len(bits) - pos
    consumed = lit_bits + pos
    ok = bool(ok and decoded == seq
              and not lit_queue
              and pos == seq_bits == len(bits)
              and trailing == 0
              and consumed == payload)
    return {"total": header + payload,
            "header": header, "payload": payload,
            "sequences": sequences, "raw": raw,
            "allocated": allocated,
            "lit_freq": lit_freq,
            "covered_counts": covered_counts,
            "covering_counts": covering_counts,
            "distinct": distinct, "q": q,
            "cum": cum, "ideal": ideal,
            "table_l": table_l,
            "lit_bits": lit_bits,
            "renorm_bits": renorm_bits,
            "final_bits": final_bits,
            "lit_lengths": lit_lengths,
            "ll_alphabet": ll_alphabet,
            "ll_values": ll_values,
            "ll_freq": ll_freq,
            "ll_lengths": ll_lengths,
            "ml_alphabet": ml_alphabet,
            "ml_freq": ml_freq,
            "ml_lengths": ml_lengths,
            "of_alphabet": of_alphabet,
            "of_freq": of_freq,
            "of_lengths": of_lengths,
            "ring_final": tuple(ring),
            "ring_hits": tuple(ring_hits),
            "explicit": explicit,
            "repeat_n": repeat_n,
            "eob_len": eob_len,
            "decode_ok": ok,
            "covered": len(decoded),
            "consumed": consumed,
            "trailing": trailing}



def lz4_core(seq, window=256, max_len=64,
             min_match=4, overlap=True,
             lazy=False, tie_largest=False,
             offset_width=16,
             literal_mode="fixed",
             token_bits=8,
             header_mode="primary",
             literal_only=False):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    width_v = max(1, ceil_log2(v)) if v > 1 else 1
    raw = []
    i = 0
    while i < n:
        if literal_only:
            raw.append((i + 1, "literal", seq[i], 1))
            i += 1
            continue
        ell, d = _lzss_best(seq, i, window, max_len,
                            overlap, tie_largest)
        emit_literal = ell < min_match
        if lazy and not emit_literal and i + 1 < n:
            ell_next, _dn = _lzss_best(
                seq, i + 1, window, max_len,
                overlap, tie_largest)
            if ell_next >= ell + 1:
                emit_literal = True
        if emit_literal:
            raw.append((i + 1, "literal", seq[i], 1))
            i += 1
        else:
            raw.append((i + 1, "match", d, ell))
            i += ell
    seqs_raw = []
    pending = []
    for start, kind, arg, ell in raw:
        if kind == "literal":
            pending.append((start, arg))
        else:
            start_seq = pending[0][0] if pending \
                else start
            seqs_raw.append(
                (start_seq, list(pending), ell, arg))
            pending = []
    if pending:
        seqs_raw.append(
            (pending[0][0], list(pending), 0, 0))
    lit_freq = Counter(
        sym for _s, lits, _e, _d in seqs_raw
        for _p, sym in lits)
    if literal_mode == "huffman":
        lit_lengths = _pm_lengths_ordered(
            lit_freq, distinct, 15)
    else:
        lit_lengths = {x: width_v for x in distinct}

    def ext_bytes(x):
        return 0 if x < 15 else (x - 15) // 255 + 1

    header = 0 if header_mode == "excluded" else 64
    sequences = []
    allocated = [0.0] * n
    covered_counts = Counter()
    covering_counts = Counter()
    cumulative = 0
    split = {"token": 0, "ll_ext": 0, "ml_ext": 0,
             "offset": 0, "literal": 0}
    for idx, (start, lits, ell, d) in enumerate(
            seqs_raw, 1):
        ll = len(lits)
        lit_bits = sum(lit_lengths[sym]
                       for _p, sym in lits)
        ll_ext = 8 * ext_bytes(ll)
        ml_ext = 8 * ext_bytes(ell - 4) if ell else 0
        off_bits = offset_width if ell else 0
        charge = (token_bits + ll_ext + ml_ext
                  + off_bits + lit_bits)
        cumulative += charge
        split["token"] += token_bits
        split["ll_ext"] += ll_ext
        split["ml_ext"] += ml_ext
        split["offset"] += off_bits
        split["literal"] += lit_bits
        for pos1, sym in lits:
            allocated[pos1 - 1] += lit_lengths[sym]
        if ell:
            copy_start = start + ll
            per = (token_bits + ll_ext + ml_ext
                   + off_bits) / ell
            for j in range(ell):
                allocated[copy_start - 1 + j] += per
                covered_counts[
                    seq[copy_start - 1 + j]] += 1
        sequences.append(
            (idx, start, ll, ell, d, token_bits,
             lit_bits, ll_ext, ml_ext, off_bits,
             charge, cumulative))
        covered_syms = [sym for _p, sym in lits]
        if ell:
            cs = start + ll
            covered_syms += seq[cs - 1:cs - 1 + ell]
        for x in set(covered_syms):
            covering_counts[x] += 1
    payload = cumulative
    # Decode by sequence expansion.
    decoded = []
    lit_queue = [sym for _s, lits, _e, _d
                 in seqs_raw for _p, sym in lits]
    ok = True
    for _start, lits, ell, d in seqs_raw:
        ll = len(lits)
        if ll > len(lit_queue):
            ok = False
            break
        decoded.extend(lit_queue[:ll])
        lit_queue = lit_queue[ll:]
        if ell:
            if not d or d > len(decoded):
                ok = False
                break
            for _ in range(ell):
                decoded.append(decoded[-d])
    total = header + payload
    ok = bool(ok and decoded == seq
              and not lit_queue)
    return {"total": total, "header": header,
            "payload": payload,
            "sequences": sequences, "raw": raw,
            "allocated": allocated,
            "lit_freq": lit_freq,
            "lit_lengths": lit_lengths,
            "width_v": width_v,
            "split": split,
            "covered_counts": covered_counts,
            "covering_counts": covering_counts,
            "distinct": distinct,
            "decode_ok": ok,
            "covered": len(decoded),
            "consumed": total if ok else 0,
            "trailing": 0}




def snappy_core(seq, window=65536, max_len=64,
                min_match=4, overlap=True,
                lazy=False, tie_largest=False,
                copy_mode="cheapest",
                literal_mode="fixed",
                preamble_mode="primary",
                tag_mode="primary",
                literal_only=False):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    width_v = max(1, ceil_log2(v)) if v > 1 else 1
    raw = []
    i = 0
    while i < n:
        if literal_only:
            raw.append((i + 1, "literal", seq[i], 1))
            i += 1
            continue
        ell, d = _lzss_best(seq, i, window, max_len,
                            overlap, tie_largest)
        emit_literal = ell < min_match
        if lazy and not emit_literal and i + 1 < n:
            ell_next, _dn = _lzss_best(
                seq, i + 1, window, max_len,
                overlap, tie_largest)
            if ell_next >= ell + 1:
                emit_literal = True
        if emit_literal:
            raw.append((i + 1, "literal", seq[i], 1))
            i += 1
        else:
            raw.append((i + 1, "match", d, ell))
            i += ell
    elems_raw = []
    pending = []
    for start, kind, arg, ell in raw:
        if kind == "literal":
            pending.append((start, arg))
        else:
            if pending:
                elems_raw.append(
                    (pending[0][0], list(pending),
                     0, 0))
                pending = []
            elems_raw.append((start, [], ell, arg))
    if pending:
        elems_raw.append(
            (pending[0][0], list(pending), 0, 0))
    lit_freq = Counter(
        sym for _s, lits, _e, _d in elems_raw
        for _p, sym in lits)
    if literal_mode == "huffman":
        lit_lengths = _pm_lengths_ordered(
            lit_freq, distinct, 15)
    else:
        lit_lengths = {x: width_v for x in distinct}

    def tag_bytes(ll):
        if tag_mode == "extended":
            return 2
        if ll - 1 < 60:
            return 1
        return min(
            5, 1 + max(
                1, (ll - 1).bit_length() // 8
                + (1 if (ll - 1).bit_length() % 8
                   else 0)))

    def copy_charge(ell, d):
        if copy_mode == "copy2":
            return 24, "copy_2"
        if copy_mode == "copy4":
            return 40, "copy_4"
        if 4 <= ell <= 11 and d < 2048:
            return 16, "copy_1"
        if d < 65536:
            return 24, "copy_2"
        return 40, "copy_4"

    preamble = 0
    if preamble_mode != "excluded":
        varint = max(
            1, (n.bit_length() + 6) // 7
            if n else 1)
        preamble = 8 * varint
    elements = []
    allocated = [0.0] * n
    covered_counts = Counter()
    covering_counts = Counter()
    cumulative = 0
    split = {"preamble": preamble,
             "literal_tag": 0,
             "literal_payload": 0,
             "copy_1": 0, "copy_2": 0,
             "copy_4": 0}
    for idx, (start, lits, ell, d) in enumerate(
            elems_raw, 1):
        if lits:
            ll = len(lits)
            tag = 8 * tag_bytes(ll)
            lit_bits = sum(lit_lengths[sym]
                           for _p, sym in lits)
            charge = tag + lit_bits
            cumulative += charge
            split["literal_tag"] += tag
            split["literal_payload"] += lit_bits
            for pos1, sym in lits:
                allocated[pos1 - 1] += (
                    lit_lengths[sym] + tag / ll)
            elements.append(
                (idx, "literal", start, ll, 0,
                 tag, lit_bits, charge,
                 cumulative))
            covered_syms = [sym for _p, sym in lits]
        else:
            charge, label = copy_charge(ell, d)
            cumulative += charge
            split[label] += charge
            per = charge / ell
            for j in range(ell):
                allocated[start - 1 + j] += per
                covered_counts[
                    seq[start - 1 + j]] += 1
            elements.append(
                (idx, "match", start, ell, d,
                 charge, 0, charge, cumulative))
            covered_syms = seq[start - 1:
                               start - 1 + ell]
        for x in set(covered_syms):
            covering_counts[x] += 1
    payload = cumulative
    decoded = []
    lit_queue = [sym for _s, lits, _e, _d
                 in elems_raw for _p, sym in lits]
    ok = True
    for _start, lits, ell, d in elems_raw:
        ll = len(lits)
        if ll > len(lit_queue):
            ok = False
            break
        decoded.extend(lit_queue[:ll])
        lit_queue = lit_queue[ll:]
        if ell:
            if not d or d > len(decoded):
                ok = False
                break
            for _ in range(ell):
                decoded.append(decoded[-d])
    total = preamble + payload
    ok = bool(ok and decoded == seq
              and not lit_queue)
    return {"total": total, "header": preamble,
            "preamble": preamble,
            "payload": payload,
            "elements": elements, "raw": raw,
            "allocated": allocated,
            "lit_freq": lit_freq,
            "lit_lengths": lit_lengths,
            "width_v": width_v,
            "split": split,
            "covered_counts": covered_counts,
            "covering_counts": covering_counts,
            "distinct": distinct,
            "decode_ok": ok,
            "covered": len(decoded),
            "consumed": total if ok else 0,
            "trailing": 0}




def lzo_core(seq, window=65536, max_len=64,
                min_match=3, overlap=True,
                lazy=False, tie_largest=False,
                copy_mode="cheapest",
                literal_mode="fixed",
                header_mode="primary",
                tag_mode="primary",
                literal_only=False):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    width_v = max(1, ceil_log2(v)) if v > 1 else 1
    raw = []
    i = 0
    while i < n:
        if literal_only:
            raw.append((i + 1, "literal", seq[i], 1))
            i += 1
            continue
        ell, d = _lzss_best(seq, i, window, max_len,
                            overlap, tie_largest)
        emit_literal = ell < min_match
        if lazy and not emit_literal and i + 1 < n:
            ell_next, _dn = _lzss_best(
                seq, i + 1, window, max_len,
                overlap, tie_largest)
            if ell_next >= ell + 1:
                emit_literal = True
        if emit_literal:
            raw.append((i + 1, "literal", seq[i], 1))
            i += 1
        else:
            raw.append((i + 1, "match", d, ell))
            i += ell
    elems_raw = []
    pending = []
    for start, kind, arg, ell in raw:
        if kind == "literal":
            pending.append((start, arg))
        else:
            if pending:
                elems_raw.append(
                    (pending[0][0], list(pending),
                     0, 0))
                pending = []
            elems_raw.append((start, [], ell, arg))
    if pending:
        elems_raw.append(
            (pending[0][0], list(pending), 0, 0))
    lit_freq = Counter(
        sym for _s, lits, _e, _d in elems_raw
        for _p, sym in lits)
    if literal_mode == "huffman":
        lit_lengths = _pm_lengths_ordered(
            lit_freq, distinct, 15)
    else:
        lit_lengths = {x: width_v for x in distinct}

    def tag_bytes(ll):
        if tag_mode == "extended":
            return 2
        if ll <= 18:
            return 1
        return 1 + (ll - 18 + 254) // 255

    def copy_charge(ell, d):
        if copy_mode == "medium":
            return 24, "medium_copy"
        if copy_mode == "long":
            extra = (max(0, ell - 33) + 254) // 255
            return 24 + 8 * extra, "long_copy"
        if ell <= 8 and d <= 16384:
            return 16, "short_copy"
        if ell <= 33 and d <= 49151:
            return 24, "medium_copy"
        extra = (max(0, ell - 33) + 254) // 255
        return 24 + 8 * extra, "long_copy"

    header_eos = 0
    if header_mode != "excluded":
        header_eos = 48
    elements = []
    allocated = [0.0] * n
    covered_counts = Counter()
    covering_counts = Counter()
    cumulative = 0
    split = {"header": header_eos // 2,
             "literal_tag": 0,
             "literal_payload": 0,
             "short_copy": 0, "medium_copy": 0,
             "long_copy": 0, "eos": header_eos // 2}
    for idx, (start, lits, ell, d) in enumerate(
            elems_raw, 1):
        if lits:
            ll = len(lits)
            tag = 8 * tag_bytes(ll)
            lit_bits = sum(lit_lengths[sym]
                           for _p, sym in lits)
            charge = tag + lit_bits
            cumulative += charge
            split["literal_tag"] += tag
            split["literal_payload"] += lit_bits
            for pos1, sym in lits:
                allocated[pos1 - 1] += (
                    lit_lengths[sym] + tag / ll)
            elements.append(
                (idx, "literal", start, ll, 0,
                 tag, lit_bits, charge,
                 cumulative))
            covered_syms = [sym for _p, sym in lits]
        else:
            charge, label = copy_charge(ell, d)
            cumulative += charge
            split[label] += charge
            per = charge / ell
            for j in range(ell):
                allocated[start - 1 + j] += per
                covered_counts[
                    seq[start - 1 + j]] += 1
            elements.append(
                (idx, "match", start, ell, d,
                 charge, 0, charge, cumulative))
            covered_syms = seq[start - 1:
                               start - 1 + ell]
        for x in set(covered_syms):
            covering_counts[x] += 1
    payload = cumulative
    decoded = []
    lit_queue = [sym for _s, lits, _e, _d
                 in elems_raw for _p, sym in lits]
    ok = True
    for _start, lits, ell, d in elems_raw:
        ll = len(lits)
        if ll > len(lit_queue):
            ok = False
            break
        decoded.extend(lit_queue[:ll])
        lit_queue = lit_queue[ll:]
        if ell:
            if not d or d > len(decoded):
                ok = False
                break
            for _ in range(ell):
                decoded.append(decoded[-d])
    total = header_eos + payload
    ok = bool(ok and decoded == seq
              and not lit_queue)
    return {"total": total, "header": header_eos,
            "preamble": header_eos,
            "payload": payload,
            "elements": elements, "raw": raw,
            "allocated": allocated,
            "lit_freq": lit_freq,
            "lit_lengths": lit_lengths,
            "width_v": width_v,
            "split": split,
            "covered_counts": covered_counts,
            "covering_counts": covering_counts,
            "distinct": distinct,
            "decode_ok": ok,
            "covered": len(decoded),
            "consumed": total if ok else 0,
            "trailing": 0}


def lzma_core(seq, window=4096, max_len=273,
              min_match=2, overlap=True,
              lazy=False, tie_largest=False,
              rep_ring=4, literal_mode="fixed",
              header_mode="primary",
              literal_only=False):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    width_v = max(1, ceil_log2(v)) if v > 1 else 1
    raw = []
    i = 0
    while i < n:
        if literal_only:
            raw.append((i + 1, "literal", seq[i], 1))
            i += 1
            continue
        ell, d = _lzss_best(seq, i, window, max_len,
                            overlap, tie_largest)
        emit_literal = ell < min_match
        if lazy and not emit_literal and i + 1 < n:
            ell_next, _dn = _lzss_best(
                seq, i + 1, window, max_len,
                overlap, tie_largest)
            if ell_next >= ell + 1:
                emit_literal = True
        if emit_literal:
            raw.append((i + 1, "literal", seq[i], 1))
            i += 1
        else:
            raw.append((i + 1, "match", d, ell))
            i += ell
    lit_freq = Counter(
        arg for _s, kind, arg, _e in raw
        if kind == "literal")
    if literal_mode == "huffman":
        lit_lengths = _pm_lengths_ordered(
            lit_freq, distinct, 15)
    else:
        lit_lengths = {x: width_v for x in distinct}
    header = 0 if header_mode == "excluded" else 104
    end_marker = 0 if header_mode == "excluded" else 32
    header_end = header + end_marker
    elements = []
    allocated = [0.0] * n
    covered_counts = Counter()
    covering_counts = Counter()
    cumulative = 0
    split = {"header": header, "literal": 0,
             "rep_match": 0,
             "explicit_match": 0,
             "end_marker": end_marker}
    ring = []
    for idx, (start, kind, arg, ell) in enumerate(
            raw, 1):
        if kind == "literal":
            charge = 2 + lit_lengths[arg]
            rep_index = -1
            d = 0
            split["literal"] += charge
            allocated[start - 1] += charge
            covered_syms = [arg]
        else:
            d = arg
            len_code = ceil_log2(ell)
            if rep_ring > 0 and d in ring:
                rep_index = ring.index(d)
                charge = 4 + len_code
                split["rep_match"] += charge
            else:
                rep_index = -1
                charge = 20 + len_code
                split["explicit_match"] += charge
            if rep_ring > 0:
                if d in ring:
                    ring.remove(d)
                ring.insert(0, d)
                del ring[rep_ring:]
            per = charge / ell
            for j in range(ell):
                allocated[start - 1 + j] += per
                covered_counts[
                    seq[start - 1 + j]] += 1
            covered_syms = seq[start - 1:
                               start - 1 + ell]
        cumulative += charge
        elements.append(
            (idx, kind, start, ell, d, rep_index,
             charge, cumulative))
        for x in set(covered_syms):
            covering_counts[x] += 1
    payload = cumulative
    decoded = []
    ok = True
    for _s, kind, arg, ell in raw:
        if kind == "literal":
            decoded.append(arg)
        else:
            if not arg or arg > len(decoded):
                ok = False
                break
            for _ in range(ell):
                decoded.append(decoded[-arg])
    total = header_end + payload
    ok = bool(ok and decoded == seq)
    return {"total": total, "header": header_end,
            "preamble": header_end,
            "payload": payload,
            "elements": elements, "raw": raw,
            "allocated": allocated,
            "lit_freq": lit_freq,
            "lit_lengths": lit_lengths,
            "width_v": width_v,
            "split": split, "ring": list(ring),
            "covered_counts": covered_counts,
            "covering_counts": covering_counts,
            "distinct": distinct,
            "decode_ok": ok,
            "covered": len(decoded),
            "consumed": total if ok else 0,
            "trailing": 0}



def lzf_core(seq, window=8192, max_len=262,
             min_match=3, overlap=True,
             lazy=False, tie_largest=False,
             run_cap=32, literal_mode="fixed",
             header_mode="primary", threshold=8,
             literal_only=False):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    width_v = max(1, ceil_log2(v)) if v > 1 else 1
    raw = []
    i = 0
    while i < n:
        if literal_only:
            raw.append(("literal", i))
            i += 1
            continue
        ell, d = _lzss_best(seq, i, window, max_len,
                            overlap, tie_largest)
        emit_literal = ell < min_match
        if lazy and not emit_literal and i + 1 < n:
            ell_next, _dn = _lzss_best(
                seq, i + 1, window, max_len,
                overlap, tie_largest)
            if ell_next >= ell + 1:
                emit_literal = True
        if emit_literal:
            raw.append(("literal", i))
            i += 1
        else:
            raw.append(("match", i, d, ell))
            i += ell
    grouped = []
    j = 0
    while j < len(raw):
        if raw[j][0] == "match":
            grouped.append(raw[j])
            j += 1
            continue
        start = raw[j][1]
        run = 0
        while (j < len(raw)
               and raw[j][0] == "literal"
               and run < run_cap):
            run += 1
            j += 1
        grouped.append(("literal", start, run))
    lit_freq = Counter()
    for item in grouped:
        if item[0] == "literal":
            for x in seq[item[1]:item[1] + item[2]]:
                lit_freq[x] += 1
    if literal_mode == "huffman":
        lit_lengths = _pm_lengths_ordered(
            lit_freq, distinct, 15)
    else:
        lit_lengths = {x: width_v for x in distinct}
    header = 32 if header_mode == "plus32" else 0
    elements = []
    allocated = [0.0] * n
    covered_counts = Counter()
    covering_counts = Counter()
    cumulative = 0
    split = {"control": 0, "literal_payload": 0,
             "short_match": 0, "long_match": 0}
    for idx, item in enumerate(grouped, 1):
        if item[0] == "literal":
            _k, start, ll = item
            payload_bits = sum(
                lit_lengths[x]
                for x in seq[start:start + ll])
            charge = 8 + payload_bits
            split["control"] += 8
            split["literal_payload"] += payload_bits
            per = charge / ll
            for t in range(ll):
                allocated[start + t] += per
            covered_syms = seq[start:start + ll]
            elements.append(
                (idx, "literal", start + 1, ll, 0,
                 charge, cumulative + charge))
        else:
            _k, start, d, ell = item
            if ell <= threshold:
                charge = 16
                split["short_match"] += charge
            else:
                charge = 24
                split["long_match"] += charge
            per = charge / ell
            for t in range(ell):
                allocated[start + t] += per
                covered_counts[seq[start + t]] += 1
            covered_syms = seq[start:start + ell]
            elements.append(
                (idx, "match", start + 1, ell, d,
                 charge, cumulative + charge))
        cumulative += charge
        for x in set(covered_syms):
            covering_counts[x] += 1
    payload = cumulative
    decoded = []
    ok = True
    for item in grouped:
        if item[0] == "literal":
            decoded.extend(
                seq[item[1]:item[1] + item[2]])
        else:
            _k, _s, d, ell = item
            if not d or d > len(decoded):
                ok = False
                break
            for _ in range(ell):
                decoded.append(decoded[-d])
    total = header + payload
    ok = bool(ok and decoded == seq)
    return {"total": total, "header": header,
            "preamble": header,
            "payload": payload,
            "elements": elements, "raw": grouped,
            "allocated": allocated,
            "lit_freq": lit_freq,
            "lit_lengths": lit_lengths,
            "width_v": width_v,
            "split": split,
            "covered_counts": covered_counts,
            "covering_counts": covering_counts,
            "distinct": distinct,
            "decode_ok": ok,
            "covered": len(decoded),
            "consumed": total if ok else 0,
            "trailing": 0}



def lzjb_core(seq, window=1024, max_len=10,
              min_match=3, overlap=True,
              lazy=False, tie_largest=False,
              block=8, literal_mode="fixed",
              header_mode="primary", match_charge=16,
              literal_only=False):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    width_v = max(1, ceil_log2(v)) if v > 1 else 1
    raw = []
    i = 0
    while i < n:
        if literal_only:
            raw.append(("literal", i, 1, 0))
            i += 1
            continue
        ell, d = _lzss_best(seq, i, window, max_len,
                            overlap, tie_largest)
        emit_literal = ell < min_match
        if lazy and not emit_literal and i + 1 < n:
            ell_next, _dn = _lzss_best(
                seq, i + 1, window, max_len,
                overlap, tie_largest)
            if ell_next >= ell + 1:
                emit_literal = True
        if emit_literal:
            raw.append(("literal", i, 1, 0))
            i += 1
        else:
            raw.append(("match", i, ell, d))
            i += ell
    lit_freq = Counter()
    for kind, start, ell, _d in raw:
        if kind == "literal":
            lit_freq[seq[start]] += 1
    if literal_mode == "huffman":
        lit_lengths = _pm_lengths_ordered(
            lit_freq, distinct, 15)
    else:
        lit_lengths = {x: width_v for x in distinct}
    header = 32 if header_mode == "plus32" else 0
    items_n = len(raw)
    blocks = (items_n + block - 1) // block \
        if items_n else 0
    full_blocks = items_n // block
    partial_items = items_n % block
    elements = []
    allocated = [0.0] * n
    covered_counts = Counter()
    covering_counts = Counter()
    cumulative = 0.0
    split = {"control_mask": 8 * blocks,
             "literal": 0, "match": 0}
    for idx, (kind, start, ell, d) in \
            enumerate(raw, 1):
        block_items = block if idx <= \
            full_blocks * block else partial_items
        mask_share = 8.0 / block_items \
            if block_items else 0.0
        if kind == "literal":
            base = lit_lengths[seq[start]]
            split["literal"] += base
            charge = base + mask_share
            allocated[start] += charge
            covered_syms = seq[start:start + 1]
        else:
            base = match_charge
            split["match"] += base
            charge = base + mask_share
            per = charge / ell
            for t in range(ell):
                allocated[start + t] += per
                covered_counts[seq[start + t]] += 1
            covered_syms = seq[start:start + ell]
        cumulative += charge
        elements.append(
            (idx, kind, start + 1, ell, d,
             charge if charge != int(charge)
             else int(charge),
             cumulative
             if cumulative != int(cumulative)
             else int(cumulative)))
        for x in set(covered_syms):
            covering_counts[x] += 1
    payload = split["control_mask"] + \
        split["literal"] + split["match"]
    decoded = []
    ok = True
    for kind, start, ell, d in raw:
        if kind == "literal":
            decoded.append(seq[start])
        else:
            if not d or d > len(decoded):
                ok = False
                break
            for _ in range(ell):
                decoded.append(decoded[-d])
    total = header + payload
    ok = bool(ok and decoded == seq)
    return {"total": total, "header": header,
            "preamble": header,
            "payload": payload,
            "elements": elements, "raw": raw,
            "allocated": allocated,
            "lit_freq": lit_freq,
            "lit_lengths": lit_lengths,
            "width_v": width_v,
            "split": split,
            "blocks": blocks,
            "full_blocks": full_blocks,
            "partial_blocks": 1 if partial_items
            else 0,
            "partial_items": partial_items,
            "block_size": block,
            "match_charge": match_charge,
            "covered_counts": covered_counts,
            "covering_counts": covering_counts,
            "distinct": distinct,
            "decode_ok": ok,
            "covered": len(decoded),
            "consumed": total if ok else 0,
            "trailing": 0}

def lzrw_core(seq, window=4096, max_len=18,
              min_match=3, overlap=True,
              lazy=False, tie_largest=False,
              block=8, literal_mode="fixed",
              header_mode="primary", match_charge=16,
              literal_only=False):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    width_v = max(1, ceil_log2(v)) if v > 1 else 1
    raw = []
    i = 0
    while i < n:
        if literal_only:
            raw.append(("literal", i, 1, 0))
            i += 1
            continue
        ell, d = _lzss_best(seq, i, window, max_len,
                            overlap, tie_largest)
        emit_literal = ell < min_match
        if lazy and not emit_literal and i + 1 < n:
            ell_next, _dn = _lzss_best(
                seq, i + 1, window, max_len,
                overlap, tie_largest)
            if ell_next >= ell + 1:
                emit_literal = True
        if emit_literal:
            raw.append(("literal", i, 1, 0))
            i += 1
        else:
            raw.append(("match", i, ell, d))
            i += ell
    lit_freq = Counter()
    for kind, start, ell, _d in raw:
        if kind == "literal":
            lit_freq[seq[start]] += 1
    if literal_mode == "huffman":
        lit_lengths = _pm_lengths_ordered(
            lit_freq, distinct, 15)
    else:
        lit_lengths = {x: width_v for x in distinct}
    header = 32 if header_mode == "plus32" else 0
    items_n = len(raw)
    blocks = (items_n + block - 1) // block \
        if items_n else 0
    full_blocks = items_n // block
    partial_items = items_n % block
    elements = []
    allocated = [0.0] * n
    covered_counts = Counter()
    covering_counts = Counter()
    cumulative = 0.0
    split = {"control_mask": 8 * blocks,
             "literal": 0, "match": 0}
    for idx, (kind, start, ell, d) in \
            enumerate(raw, 1):
        block_items = block if idx <= \
            full_blocks * block else partial_items
        mask_share = 8.0 / block_items \
            if block_items else 0.0
        if kind == "literal":
            base = lit_lengths[seq[start]]
            split["literal"] += base
            charge = base + mask_share
            allocated[start] += charge
            covered_syms = seq[start:start + 1]
        else:
            base = match_charge
            split["match"] += base
            charge = base + mask_share
            per = charge / ell
            for t in range(ell):
                allocated[start + t] += per
                covered_counts[seq[start + t]] += 1
            covered_syms = seq[start:start + ell]
        cumulative += charge
        elements.append(
            (idx, kind, start + 1, ell, d,
             charge if charge != int(charge)
             else int(charge),
             cumulative
             if cumulative != int(cumulative)
             else int(cumulative)))
        for x in set(covered_syms):
            covering_counts[x] += 1
    payload = split["control_mask"] + \
        split["literal"] + split["match"]
    decoded = []
    ok = True
    for kind, start, ell, d in raw:
        if kind == "literal":
            decoded.append(seq[start])
        else:
            if not d or d > len(decoded):
                ok = False
                break
            for _ in range(ell):
                decoded.append(decoded[-d])
    total = header + payload
    ok = bool(ok and decoded == seq)
    return {"total": total, "header": header,
            "preamble": header,
            "payload": payload,
            "elements": elements, "raw": raw,
            "allocated": allocated,
            "lit_freq": lit_freq,
            "lit_lengths": lit_lengths,
            "width_v": width_v,
            "split": split,
            "blocks": blocks,
            "full_blocks": full_blocks,
            "partial_blocks": 1 if partial_items
            else 0,
            "partial_items": partial_items,
            "block_size": block,
            "match_charge": match_charge,
            "covered_counts": covered_counts,
            "covering_counts": covering_counts,
            "distinct": distinct,
            "decode_ok": ok,
            "covered": len(decoded),
            "consumed": total if ok else 0,
            "trailing": 0}


def _length_bits(pos):
    for limit, bits in ((16, 12), (32, 11),
                        (64, 10), (128, 9),
                        (256, 8), (512, 7),
                        (1024, 6), (2048, 5)):
        if pos < limit:
            return bits
    return 4


def lznt1_core(seq, window=4096, chunk_size=4096,
               min_match=3, overlap=True,
               lazy=False, tie_largest=False,
               block=8, literal_mode="fixed",
               header_mode="primary",
               match_charge=16, literal_only=False,
               fixed_length_bits=None):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    width_v = max(1, ceil_log2(v)) if v > 1 else 1
    chunks = [seq[i:i + chunk_size]
              for i in range(0, n, chunk_size)] \
        if n else []
    raw = []
    for ci, chunk in enumerate(chunks):
        base = ci * chunk_size
        i = 0
        while i < len(chunk):
            if literal_only:
                raw.append((ci, "literal", base + i,
                            i, 1, 0, 0))
                i += 1
                continue
            lb = fixed_length_bits \
                if fixed_length_bits else \
                _length_bits(i)
            cap = (1 << lb) + 2
            eff_w = min(window, i,
                        1 << (16 - lb))
            ell, d = _lzss_best(
                chunk, i, eff_w, cap, overlap,
                tie_largest)
            emit_literal = ell < min_match
            if lazy and not emit_literal \
                    and i + 1 < len(chunk):
                lb2 = fixed_length_bits \
                    if fixed_length_bits else \
                    _length_bits(i + 1)
                ell_next, _dn = _lzss_best(
                    chunk, i + 1,
                    min(window, i + 1,
                        1 << (16 - lb2)),
                    (1 << lb2) + 2, overlap,
                    tie_largest)
                if ell_next >= ell + 1:
                    emit_literal = True
            if emit_literal:
                raw.append((ci, "literal", base + i,
                            i, 1, 0, 0))
                i += 1
            else:
                raw.append((ci, "match", base + i,
                            i, ell, d, lb))
                i += ell
    lit_freq = Counter()
    for _ci, kind, start, _pos, _ell, _d, _lb \
            in raw:
        if kind == "literal":
            lit_freq[seq[start]] += 1
    if literal_mode == "huffman":
        lit_lengths = _pm_lengths_ordered(
            lit_freq, distinct, 15)
    else:
        lit_lengths = {x: width_v for x in distinct}
    header = 0 if header_mode == "excluded" \
        else 16 * len(chunks)
    per_chunk_items = [0] * len(chunks)
    for item in raw:
        per_chunk_items[item[0]] += 1
    blocks = sum((c + block - 1) // block
                 for c in per_chunk_items)
    full_blocks = sum(c // block
                      for c in per_chunk_items)
    partial_blocks = sum(1 for c in per_chunk_items
                         if c % block)
    partial_items = per_chunk_items[-1] % block \
        if per_chunk_items else 0
    # block membership: (chunk, index-in-chunk)
    counters = Counter()
    block_sizes = []
    item_block = []
    for item in raw:
        ci = item[0]
        pos_in_chunk = counters[ci]
        counters[ci] += 1
        bi = pos_in_chunk // block
        item_block.append((ci, bi))
    block_count = Counter(item_block)
    block_starts = []
    seen_blocks = set()
    for item, key in zip(raw, item_block):
        if key not in seen_blocks:
            seen_blocks.add(key)
            block_starts.append(item[2] + 1)
    elements = []
    allocated = [0.0] * n
    covered_counts = Counter()
    covering_counts = Counter()
    cumulative = 0.0
    split = {"chunk_header": header,
             "flag_mask": 8 * blocks,
             "literal": 0, "match": 0}
    per_chunk_bits = [0] * len(chunks)
    for idx, (ci, kind, start, pos, ell, d, lb) \
            in enumerate(raw, 1):
        mask_share = 8.0 / block_count[
            item_block[idx - 1]]
        header_share = (16.0 / per_chunk_items[ci]
                        if header else 0.0)
        if kind == "literal":
            base = lit_lengths[seq[start]]
            split["literal"] += base
            charge = base + mask_share + header_share
            allocated[start] += charge
            covered_syms = seq[start:start + 1]
        else:
            base = match_charge
            split["match"] += base
            charge = base + mask_share + header_share
            per = charge / ell
            for t in range(ell):
                allocated[start + t] += per
                covered_counts[seq[start + t]] += 1
            covered_syms = seq[start:start + ell]
        per_chunk_bits[ci] += base
        cumulative += charge
        elements.append(
            (idx, ci, kind, start + 1, pos, ell, d,
             lb,
             charge if charge != int(charge)
             else int(charge),
             cumulative
             if cumulative != int(cumulative)
             else int(cumulative)))
        for x in set(covered_syms):
            covering_counts[x] += 1
    for ci in range(len(chunks)):
        cblocks = (per_chunk_items[ci] + block - 1) \
            // block
        per_chunk_bits[ci] += 8 * cblocks + \
            (16 if header else 0)
    payload = split["flag_mask"] + \
        split["literal"] + split["match"]
    decoded = []
    ok = True
    for ci, chunk in enumerate(chunks):
        out = []
        for _ci, kind, start, _pos, ell, d, _lb \
                in [r for r in raw if r[0] == ci]:
            if kind == "literal":
                out.append(seq[start])
            else:
                if not d or d > len(out):
                    ok = False
                    break
                for _ in range(ell):
                    out.append(out[-d])
        if out != chunk:
            ok = False
        decoded.extend(out)
    total = header + payload
    ok = bool(ok and decoded == seq)
    per_chunk = tuple(
        (ci, min(chunk_size, n - ci * chunk_size),
         per_chunk_items[ci],
         sum(1 for r in raw
             if r[0] == ci and r[1] == "literal"),
         sum(1 for r in raw
             if r[0] == ci and r[1] == "match"),
         per_chunk_bits[ci])
        for ci in range(len(chunks)))
    return {"total": total, "header": header,
            "preamble": header,
            "payload": payload,
            "elements": elements, "raw": raw,
            "allocated": allocated,
            "lit_freq": lit_freq,
            "lit_lengths": lit_lengths,
            "width_v": width_v,
            "split": split,
            "blocks": blocks,
            "full_blocks": full_blocks,
            "partial_blocks": partial_blocks,
            "partial_items": partial_items,
            "block_size": block,
            "match_charge": match_charge,
            "covered_counts": covered_counts,
            "covering_counts": covering_counts,
            "distinct": distinct,
            "decode_ok": ok,
            "covered": len(decoded),
            "consumed": total if ok else 0,
            "trailing": 0,
            "chunks": len(chunks),
            "chunk_size": chunk_size,
            "per_chunk": per_chunk,
            "block_starts": block_starts}



def _lzx_slot(of, ring, repeat_ring):
    if repeat_ring and of in ring:
        slot = ring.index(of)
        if slot == 1:
            ring[0], ring[1] = ring[1], ring[0]
        elif slot == 2:
            ring[:] = [ring[2], ring[0], ring[1]]
        return slot, 0, 0
    if of == 1:
        slot, extra, value = 3, 0, 0
    else:
        extra = of.bit_length() - 1
        slot = 3 + extra
        value = of - (1 << extra)
    if repeat_ring:
        ring[:] = [of, ring[0], ring[1]]
    return slot, extra, value


def lzx_core(seq, window=32768, block_size=32768,
             min_match=2, max_len=257, overlap=True,
             lazy=False, tie_largest=False,
             repeat_ring=True,
             literal_mode="huffman",
             header_mode="primary", extra_plus=0,
             literal_only=False):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index_of = {x: i for i, x in enumerate(distinct)}
    width_v = max(1, ceil_log2(v)) if v > 1 else 1
    blocks_seq = [seq[i:i + block_size]
                  for i in range(0, n, block_size)] \
        if n else []
    raw = []
    for bi, block in enumerate(blocks_seq):
        base = bi * block_size
        ring = [1, 1, 1]
        i = 0
        while i < len(block):
            if literal_only:
                raw.append((bi, "literal", base + i,
                            1, 0, -1, -1, 0, 0,
                            index_of[block[i]], None))
                i += 1
                continue
            ell, d = _lzss_best(
                block, i, window, max_len,
                overlap, tie_largest)
            emit_literal = ell < min_match
            if lazy and not emit_literal \
                    and i + 1 < len(block):
                ell_next, _dn = _lzss_best(
                    block, i + 1, window, max_len,
                    overlap, tie_largest)
                if ell_next >= ell + 1:
                    emit_literal = True
            if emit_literal:
                raw.append((bi, "literal", base + i,
                            1, 0, -1, -1, 0, 0,
                            index_of[block[i]], None))
                i += 1
            else:
                slot, extra, value = _lzx_slot(
                    d, ring, repeat_ring)
                lh = min(ell - 2, 7)
                ls = ell - 10 if ell >= 10 else None
                raw.append((bi, "match", base + i,
                            ell, d, slot, lh, extra,
                            value, v + slot * 8 + lh,
                            ls))
                i += ell
    lit_freq = Counter()
    for item in raw:
        if item[1] == "literal":
            lit_freq[seq[item[2]]] += 1
    per_block_items = [0] * len(blocks_seq)
    for item in raw:
        per_block_items[item[0]] += 1
    main_lengths = []
    length_lengths = []
    block_headers = []
    for bi in range(len(blocks_seq)):
        items = [r for r in raw if r[0] == bi]
        main_freq = Counter(r[9] for r in items)
        len_freq = Counter(r[10] for r in items
                           if r[10] is not None)
        ml, _, _ = huffman_tree(main_freq)
        ll, _, _ = huffman_tree(len_freq)
        main_lengths.append(ml)
        length_lengths.append(ll)
        block_headers.append(
            0 if header_mode == "excluded" else
            24 + 4 * len(main_freq)
            + 4 * len(len_freq))
    header = sum(block_headers)
    elements = []
    element_bases = []
    allocated = [0.0] * n
    covered_counts = Counter()
    covering_counts = Counter()
    cumulative = 0.0
    split = {"block_header": header, "main_tree": 0,
             "length_tree": 0, "extra_offset": 0}
    per_block_bits = list(block_headers)
    for idx, (bi, kind, start, ell, d, slot, lh,
              extra, _value, sym, ls) in \
            enumerate(raw, 1):
        if kind == "literal" and \
                literal_mode == "fixed":
            main_bits = width_v
        else:
            main_bits = main_lengths[bi][sym]
        length_bits = length_lengths[bi][ls] \
            if ls is not None else 0
        extra_bits = extra + (
            extra_plus if kind == "match"
            and slot >= 3 else 0)
        split["main_tree"] += main_bits
        split["length_tree"] += length_bits
        split["extra_offset"] += extra_bits
        base_charge = main_bits + length_bits \
            + extra_bits
        element_bases.append(base_charge)
        header_share = (
            block_headers[bi] / per_block_items[bi]
            if per_block_items[bi] else 0.0)
        charge = base_charge + header_share
        if kind == "literal":
            allocated[start] += charge
            covered_syms = seq[start:start + 1]
        else:
            per = charge / ell
            for t in range(ell):
                allocated[start + t] += per
                covered_counts[seq[start + t]] += 1
            covered_syms = seq[start:start + ell]
        per_block_bits[bi] += base_charge
        cumulative += charge
        elements.append(
            (idx, bi, kind, start + 1, ell, d,
             slot, lh, extra,
             charge if charge != int(charge)
             else int(charge),
             cumulative
             if cumulative != int(cumulative)
             else int(cumulative)))
        for x in set(covered_syms):
            covering_counts[x] += 1
    payload = split["main_tree"] \
        + split["length_tree"] \
        + split["extra_offset"]
    decoded = []
    ok = True
    for bi, block in enumerate(blocks_seq):
        out = []
        ring = [1, 1, 1]
        for r in [x for x in raw if x[0] == bi]:
            if r[1] == "literal":
                out.append(seq[r[2]])
            else:
                slot, value = r[5], r[8]
                if slot <= 2:
                    of = ring[slot]
                    if slot == 1:
                        ring[0], ring[1] = \
                            ring[1], ring[0]
                    elif slot == 2:
                        ring[:] = [ring[2], ring[0],
                                   ring[1]]
                elif slot == 3:
                    of = 1
                    if repeat_ring:
                        ring[:] = [of, ring[0],
                                   ring[1]]
                else:
                    e = slot - 3
                    of = (1 << e) + value
                    if repeat_ring:
                        ring[:] = [of, ring[0],
                                   ring[1]]
                if of != r[4] or not of \
                        or of > len(out):
                    ok = False
                    break
                for _ in range(r[3]):
                    out.append(out[-of])
        if out != block:
            ok = False
        decoded.extend(out)
    total = header + payload
    ok = bool(ok and decoded == seq)
    per_block = tuple(
        (bi, min(block_size, n - bi * block_size),
         per_block_items[bi],
         sum(1 for r in raw
             if r[0] == bi and r[1] == "literal"),
         sum(1 for r in raw
             if r[0] == bi and r[1] == "match"),
         per_block_bits[bi])
        for bi in range(len(blocks_seq)))
    return {"total": total, "header": header,
            "preamble": header,
            "payload": payload,
            "elements": elements, "raw": raw,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": lit_freq,
            "width_v": width_v,
            "split": split,
            "blocks": len(blocks_seq),
            "block_size": block_size,
            "window": window,
            "min_match": min_match,
            "max_len": max_len,
            "block_headers": block_headers,
            "main_distinct": sum(
                len(x) for x in main_lengths),
            "length_distinct": sum(
                len(x) for x in length_lengths),
            "covered_counts": covered_counts,
            "covering_counts": covering_counts,
            "distinct": distinct,
            "decode_ok": ok,
            "covered": len(decoded),
            "consumed": total if ok else 0,
            "trailing": 0,
            "per_block": per_block}



def _bzip2_run_symbols(run_len):
    bits = bin(run_len + 1)[3:]
    return [int(ch) for ch in reversed(bits)]


def bzip2_core(seq, block_size=4096, use_bwt=True,
               use_mtf=True, use_rle=True,
               sentinel_first=False, group_size=50,
               header_mode="primary",
               fixed_width=False):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    blocks_seq = [seq[i:i + block_size]
                  for i in range(0, n, block_size)] \
        if n else []
    elements = []
    element_bases = []
    element_ends = []
    allocated = [0.0] * n
    covering_counts = Counter()
    covered_counts = Counter()
    split = {"block_header": 0, "selector": 0,
             "table_header": 0, "coded": 0}
    block_headers = []
    block_overheads = []
    per_block = []
    mtf_all = []
    zero_runs = []
    huff_lengths = []
    counts = Counter()
    a_sizes = []
    groups_total = 0
    cumulative = 0.0
    decoded = []
    ok = True
    for bi, block in enumerate(blocks_seq):
        base = bi * block_size
        block_distinct = _sorted_syms(set(block))
        sent = sentinel_of(block)
        if sentinel_first:
            alphabet = [sent] + block_distinct
        else:
            alphabet = block_distinct + [sent]
        a_size = len(alphabet)
        a_sizes.append(a_size)
        rank = {x: i for i, x in enumerate(alphabet)}
        if use_bwt:
            ext = block + [sent]
            order = cyclic_shift_order(
                [rank[x] for x in ext])
            last = [ext[i - 1] for i in order]
            primary_index = order.index(0)
            covered_pos = [
                base + i - 1 if i else None
                for i in order]
        else:
            ext = list(block)
            last = list(block)
            primary_index = 0
            covered_pos = [base + j
                           for j in range(len(block))]
        if use_mtf:
            mtf = mtf_encode(last, alphabet)
        else:
            mtf = []
        mtf_all.extend(mtf)
        block_zero_runs = (
            [ln for val, ln in runs_of(mtf)
             if val == 0] if use_mtf else [])
        zero_runs.extend(block_zero_runs)
        coded = []
        if use_mtf:
            j = 0
            while j < len(mtf):
                if mtf[j] == 0 and use_rle:
                    run_len = 1
                    while j + run_len < len(mtf) \
                            and mtf[j + run_len] == 0:
                        run_len += 1
                    cover = tuple(
                        range(j, j + run_len))
                    for sym in _bzip2_run_symbols(
                            run_len):
                        coded.append(
                            (sym,
                             "runa" if sym == 0
                             else "runb", cover))
                    j += run_len
                elif mtf[j] == 0:
                    coded.append((0, "zero", (j,)))
                    j += 1
                else:
                    coded.append(
                        (mtf[j] + 1, "nonzero", (j,)))
                    j += 1
            eob = a_size + 1
            coded_alpha = a_size + 2
        else:
            for j, x in enumerate(last):
                coded.append((rank[x], "bwt", (j,)))
            eob = a_size
            coded_alpha = a_size + 1
        coded.append((eob, "eob", ()))
        freq = Counter(sym for sym, _k, _c in coded)
        if fixed_width:
            width = max(1, ceil_log2(coded_alpha)) \
                if coded_alpha > 1 else 1
            lengths = {sym: (width if freq.get(sym)
                             else 0)
                       for sym in range(coded_alpha)}
            table_bits = 0
        else:
            lengths = _pm_lengths_ordered(
                freq, list(range(coded_alpha)), 20)
            table_bits = 5
            prev_len = lengths[0]
            for sym in range(coded_alpha):
                table_bits += 1 + 2 * abs(
                    lengths[sym] - prev_len)
                prev_len = lengths[sym]
        huff_lengths.extend(
            lengths[sym] for sym in range(coded_alpha))
        groups = -(-len(coded) // group_size)
        groups_total += groups
        selector_bits = 3 + 15 + groups
        header_bits = 0 if header_mode == "excluded" \
            else 48 + 16 + 16 * (-(-a_size // 16))
        coded_bits = sum(lengths[sym]
                         for sym, _k, _c in coded)
        overhead = (header_bits + selector_bits
                    + table_bits)
        block_headers.append(header_bits)
        block_overheads.append(overhead)
        split["block_header"] += header_bits
        split["selector"] += selector_bits
        split["table_header"] += table_bits
        split["coded"] += coded_bits
        per_block.append(
            (bi, len(block), a_size, primary_index,
             len(block_zero_runs),
             len(coded), groups,
             overhead + coded_bits))
        spread = (overhead + lengths[eob]) / len(block)
        for t in range(len(block)):
            allocated[base + t] += spread
        for sym, kind, cover in coded:
            counts[kind] += 1
            element_bases.append(lengths[sym])
            if kind == "eob":
                element_ends.append(len(block))
            else:
                element_ends.append(max(cover) + 1)
            charge = lengths[sym] + overhead / len(coded)
            cumulative += charge
            elements.append(
                (len(elements) + 1, bi, sym, kind,
                 charge if charge != int(charge)
                 else int(charge),
                 cumulative
                 if cumulative != int(cumulative)
                 else int(cumulative)))
            if kind == "eob":
                continue
            share = lengths[sym] / len(cover)
            seen_syms = set()
            for j in cover:
                pos = covered_pos[j]
                if pos is None:
                    for t in range(len(block)):
                        allocated[base + t] += \
                            share / len(block)
                else:
                    allocated[pos] += share
                    seen_syms.add(seq[pos])
            for x in seen_syms:
                covering_counts[x] += 1
        if use_mtf:
            for j, v in enumerate(mtf):
                if v == 0 and covered_pos[j] \
                        is not None:
                    covered_counts[
                        seq[covered_pos[j]]] += 1
        # Decode: Huffman/fixed decode, expand runs,
        # inverse MTF, inverse BWT.
        symbols = [sym for sym, _k, _c in coded]
        if fixed_width:
            bitstr = "".join(
                format(sym, "b").zfill(width)
                for sym in symbols)
            got = [int(bitstr[i:i + width], 2)
                   for i in range(0, len(bitstr),
                                  width)]
            consumed = len(bitstr)
        else:
            codes = _canonical(
                lengths, list(range(coded_alpha)))
            bitstr = "".join(codes[sym]
                             for sym in symbols)
            rev = {c: sym for sym, c in codes.items()}
            got = []
            cur = ""
            for ch in bitstr:
                cur += ch
                if cur in rev:
                    got.append(rev[cur])
                    cur = ""
            consumed = len(bitstr) - len(cur)
            if cur:
                ok = False
        if got != symbols or consumed != coded_bits:
            ok = False
        if use_mtf:
            mtf_out = []
            pending = []
            for sym in got:
                if sym == eob:
                    break
                if use_rle and sym in (0, 1):
                    pending.append(sym)
                    continue
                if pending:
                    run_len = sum(
                        (d + 1) * (1 << k)
                        for k, d in enumerate(pending))
                    mtf_out.extend([0] * run_len)
                    pending = []
                mtf_out.append(
                    0 if sym == 0 else sym - 1)
            if pending:
                run_len = sum(
                    (d + 1) * (1 << k)
                    for k, d in enumerate(pending))
                mtf_out.extend([0] * run_len)
            lst = list(alphabet)
            last_out = []
            for idx in mtf_out:
                x = lst[idx]
                last_out.append(x)
                if idx:
                    lst.pop(idx)
                    lst.insert(0, x)
        else:
            last_out = [alphabet[sym] for sym in got
                        if sym != eob]
        if use_bwt:
            starts = {}
            for pos, x in enumerate(sorted(
                    last_out, key=lambda y: rank[y])):
                starts.setdefault(x, pos)
            seen = Counter()
            lf = []
            for x in last_out:
                lf.append(starts[x] + seen[x])
                seen[x] += 1
            collected = []
            idx = primary_index
            for _ in range(len(last_out)):
                collected.append(last_out[idx])
                idx = lf[idx]
            rebuilt = collected[::-1]
            block_out = rebuilt[:-1]
            if rebuilt != ext:
                ok = False
        else:
            block_out = last_out
        if block_out != block:
            ok = False
        decoded.extend(block_out)
    header = split["block_header"]
    total = sum(split.values())
    payload = total - header
    ok = bool(ok and decoded == seq)
    return {"total": total, "header": header,
            "preamble": header, "payload": payload,
            "elements": elements,
            "element_bases": element_bases,
            "element_ends": element_ends,
            "allocated": allocated,
            "lit_freq": Counter(seq),
            "split": split,
            "blocks": len(blocks_seq),
            "block_size": block_size,
            "group_size": group_size,
            "block_headers": block_headers,
            "block_overheads": block_overheads,
            "per_block": tuple(per_block),
            "mtf": mtf_all, "zero_runs": zero_runs,
            "huff_lengths": huff_lengths,
            "counts": counts, "a_sizes": a_sizes,
            "groups": groups_total,
            "covering_counts": covering_counts,
            "covered_counts": covered_counts,
            "distinct": distinct,
            "decode_ok": ok, "covered": len(decoded),
            "consumed": total if ok else 0,
            "trailing": 0}


def _xz_varint_bits(value):
    return 8 * (-(-max(1, value.bit_length()) // 7))


def xz_core(seq, chunk_size=4096, window=4096,
            min_match=2, max_len=273, overlap=True,
            lazy=False, tie_largest=False,
            rep_ring=4, dict_reset_every=False,
            state_reset_every=True,
            chunk_mode="choice",
            container_mode="primary",
            literal_extra=2):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    wlit = max(1, ceil_log2(v)) if v else 0
    chunks_seq = [seq[i:i + chunk_size]
                  for i in range(0, n, chunk_size)] \
        if n else []
    elements = []
    element_bases = []
    allocated = [0.0] * n
    covering_counts = Counter()
    covered_counts = Counter()
    lit_freq = Counter()
    counts = Counter()
    ml_vals = []
    of_vals = []
    rep_slots = []
    per_chunk = []
    chunk_headers = 0
    chunk_payloads = 0
    cumulative = 0
    decoded = []
    ok = True
    for ci, chunk in enumerate(chunks_seq):
        base = ci * chunk_size
        m = len(chunk)
        raw = []
        i = 0
        while i < m:
            ell, d = _lzss_best(chunk, i, window,
                                max_len, overlap,
                                tie_largest)
            emit_literal = ell < min_match
            if lazy and not emit_literal \
                    and i + 1 < m:
                ell_next, _dn = _lzss_best(
                    chunk, i + 1, window, max_len,
                    overlap, tie_largest)
                if ell_next >= ell + 1:
                    emit_literal = True
            if emit_literal:
                raw.append((i, "literal",
                            chunk[i], 1))
                i += 1
            else:
                raw.append((i, "match", d, ell))
                i += ell
        ring = []
        tokens = []
        token_bits = 0
        for start, kind, arg, ell in raw:
            if kind == "literal":
                charge = literal_extra + wlit
                tokens.append(
                    (kind, start, ell, arg, -1,
                     charge))
            else:
                len_code = ceil_log2(ell)
                if rep_ring > 0 and arg in ring:
                    slot = ring.index(arg)
                    charge = 4 + len_code
                    tkind = "rep_match"
                else:
                    slot = -1
                    charge = 20 + len_code
                    tkind = "explicit_match"
                if rep_ring > 0:
                    if arg in ring:
                        ring.remove(arg)
                    ring.insert(0, arg)
                    del ring[rep_ring:]
                tokens.append(
                    (tkind, start, ell, arg, slot,
                     charge))
            token_bits += charge
        props = 8 if (state_reset_every
                      or ci == 0) else 0
        lzma_header = 40 + props
        lzma_payload = token_bits + 32
        uncomp_header = 24
        uncomp_payload = m * wlit
        if chunk_mode == "uncompressed":
            choice = "uncompressed"
        elif chunk_mode == "lzma":
            choice = "lzma"
        else:
            choice = ("lzma" if lzma_header
                      + lzma_payload
                      <= uncomp_header
                      + uncomp_payload
                      else "uncompressed")
        if dict_reset_every or ci == 0:
            reset = "dict+state+props"
        elif state_reset_every:
            reset = "state+props"
        else:
            reset = "none"
        if choice == "lzma":
            header_bits = lzma_header
            payload_bits = lzma_payload
        else:
            header_bits = uncomp_header
            payload_bits = uncomp_payload
            reset = "uncompressed"
        chunk_headers += header_bits
        chunk_payloads += payload_bits
        savings = (uncomp_header + uncomp_payload
                   - header_bits - payload_bits)
        per_chunk.append(
            (ci, m, choice, reset,
             len(tokens) if choice == "lzma" else 0,
             header_bits, payload_bits, savings))
        counts[choice + "_chunk"] += 1
        spread = header_bits / m
        for t in range(m):
            allocated[base + t] += spread
        if choice == "lzma":
            end_spread = 32 / m
            for t in range(m):
                allocated[base + t] += end_spread
            for tkind, start, ell, arg, slot, \
                    charge in tokens:
                counts[tkind] += 1
                cumulative += charge
                elements.append(
                    (len(elements) + 1, ci, tkind,
                     base + start + 1, ell, arg,
                     charge, cumulative))
                element_bases.append(charge)
                covered_syms = chunk[start:
                                     start + ell]
                per = charge / ell
                for t in range(ell):
                    allocated[base + start + t] \
                        += per
                for x in set(covered_syms):
                    covering_counts[x] += 1
                if tkind == "literal":
                    lit_freq[arg] += 1
                else:
                    ml_vals.append(ell)
                    of_vals.append(arg)
                    if slot >= 0:
                        rep_slots.append(slot)
                    for t in range(ell):
                        covered_counts[
                            chunk[start + t]] += 1
            out = []
            for tkind, start, ell, arg, slot, \
                    charge in tokens:
                if tkind == "literal":
                    out.append(arg)
                elif not arg or arg > len(out):
                    ok = False
                    break
                else:
                    for _ in range(ell):
                        out.append(out[-arg])
        else:
            cumulative += payload_bits
            elements.append(
                (len(elements) + 1, ci,
                 "uncompressed", base + 1, m, 0,
                 payload_bits, cumulative))
            element_bases.append(payload_bits)
            for t in range(m):
                allocated[base + t] += wlit
            for x in set(chunk):
                covering_counts[x] += 1
            out = list(chunk)
        if out != chunk:
            ok = False
        decoded.extend(out)
    end_control = 8
    block_padding = (-(64 + chunk_headers
                       + chunk_payloads
                       + end_control)) % 32
    check_bits = 64
    unpadded = -(-(64 + chunk_headers
                   + chunk_payloads + end_control
                   + check_bits) // 8)
    varints = (_xz_varint_bits(1),
               _xz_varint_bits(unpadded),
               _xz_varint_bits(n))
    index_pre = 8 + sum(varints)
    index_bits = index_pre + (-index_pre) % 32 + 32
    split = {"stream_header": 96,
             "block_header": 64,
             "chunk_headers": chunk_headers,
             "chunk_payloads": chunk_payloads,
             "end_control": end_control,
             "block_padding": block_padding,
             "check": check_bits,
             "index": index_bits,
             "stream_footer": 96}
    if container_mode == "no_container":
        for key in ("stream_header", "block_header",
                    "block_padding", "check",
                    "index", "stream_footer"):
            split[key] = 0
    elif container_mode == "no_index_footer_check":
        for key in ("check", "index",
                    "stream_footer"):
            split[key] = 0
    elif container_mode == "no_header":
        split["stream_header"] = 0
        split["block_header"] = 0
    total = sum(split.values())
    payload = chunk_payloads
    header = total - payload
    fixed = total - chunk_headers - chunk_payloads
    if n:
        per = fixed / n
        for t in range(n):
            allocated[t] += per
    ok = bool(ok and decoded == seq)
    return {"total": total, "header": header,
            "preamble": header, "payload": payload,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": lit_freq,
            "split": split,
            "chunks": len(chunks_seq),
            "chunk_size": chunk_size,
            "window": window,
            "per_chunk": tuple(per_chunk),
            "counts": counts,
            "ml_vals": ml_vals, "of_vals": of_vals,
            "rep_slots": rep_slots,
            "wlit": wlit,
            "unpadded": unpadded,
            "varints": varints,
            "fixed": fixed,
            "covering_counts": covering_counts,
            "covered_counts": covered_counts,
            "distinct": distinct,
            "decode_ok": ok, "covered": len(decoded),
            "consumed": total if ok else 0,
            "trailing": 0}



_GZIP_LEN_BASE = (3, 4, 5, 6, 7, 8, 9, 10, 11, 13,
                  15, 17, 19, 23, 27, 31, 35, 43,
                  51, 59, 67, 83, 99, 115, 131,
                  163, 195, 227, 258)
_GZIP_LEN_EXTRA = (0, 0, 0, 0, 0, 0, 0, 0, 1, 1,
                   1, 1, 2, 2, 2, 2, 3, 3, 3, 3,
                   4, 4, 4, 4, 5, 5, 5, 5, 0)
_GZIP_DIST_BASE = (1, 2, 3, 4, 5, 7, 9, 13, 17,
                   25, 33, 49, 65, 97, 129, 193,
                   257, 385, 513, 769, 1025,
                   1537, 2049, 3073, 4097, 6145,
                   8193, 12289, 16385, 24577)
_GZIP_DIST_EXTRA = (0, 0, 0, 0, 1, 1, 2, 2, 3, 3,
                    4, 4, 5, 5, 6, 6, 7, 7, 8, 8,
                    9, 9, 10, 10, 11, 11, 12,
                    12, 13, 13)


def _gzip_len_symbol(ml):
    if ml <= 3:
        return 257, 3, 0
    if ml >= 258:
        return 285, 258, 0
    for idx in range(len(_GZIP_LEN_BASE) - 1):
        if _GZIP_LEN_BASE[idx] <= ml \
                < _GZIP_LEN_BASE[idx + 1]:
            return (257 + idx,
                    _GZIP_LEN_BASE[idx],
                    _GZIP_LEN_EXTRA[idx])
    return 285, 258, 0


def _gzip_dist_symbol(of):
    of = min(max(of, 1), 32768)
    for idx in range(len(_GZIP_DIST_BASE) - 1):
        if _GZIP_DIST_BASE[idx] <= of \
                < _GZIP_DIST_BASE[idx + 1]:
            return (idx, _GZIP_DIST_BASE[idx],
                    _GZIP_DIST_EXTRA[idx])
    return (29, _GZIP_DIST_BASE[29],
            _GZIP_DIST_EXTRA[29])


def _gzip_rle(lengths):
    out = []
    i = 0
    total = len(lengths)
    while i < total:
        val = lengths[i]
        run = 1
        while i + run < total \
                and lengths[i + run] == val:
            run += 1
        if val == 0 and run >= 11:
            take = min(run, 138)
            out.append((18, take, 7))
        elif val == 0 and run >= 3:
            take = min(run, 10)
            out.append((17, take, 3))
        elif val != 0 and i > 0 \
                and lengths[i - 1] == val \
                and run >= 3:
            take = min(run, 6)
            out.append((16, take, 2))
        else:
            take = 1
            out.append((val, 1, 0))
        i += take
    return out


def gzip_core(seq, window=32768, min_match=3,
              max_len=258, overlap=True, lazy=False,
              tie_largest=False,
              block_mode="dynamic",
              container_mode="primary",
              member_size=None,
              header_extra_bits=0):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    wlit = max(1, ceil_log2(v)) if v else 0
    if member_size:
        chunks = [seq[i:i + member_size]
                  for i in range(0, n, member_size)]
        if not chunks:
            chunks = [[]]
    else:
        chunks = [seq]
    elements = []
    element_bases = []
    allocated = [0.0] * n
    covering_counts = Counter()
    covered_counts = Counter()
    lit_freq = Counter()
    counts = Counter()
    ml_vals = []
    of_vals = []
    len_syms = []
    dist_syms = []
    len_extras = []
    dist_extras = []
    per_member = []
    split = {"gzip_header": 0, "block_header": 0,
             "table": 0, "tokens": 0, "eob": 0,
             "padding": 0, "trailer": 0}
    cumulative = 0
    decoded = []
    ok = True
    first_ll = tuple(0 for _ in range(286))
    first_dist = tuple(0 for _ in range(30))
    first_cl = tuple(0 for _ in range(19))
    first_rle = []
    for mi, chunk in enumerate(chunks):
        base = (mi * member_size if member_size
                else 0)
        m = len(chunk)
        chunk_distinct = _sorted_syms(set(chunk))
        sym_of = {x: i for i, x in
                  enumerate(chunk_distinct)}
        raw = []
        if block_mode == "stored":
            raw = []
        elif block_mode == "static":
            raw = [(i, "literal", chunk[i], 1)
                   for i in range(m)]
        else:
            i = 0
            while i < m:
                ell, d = _lzss_best(
                    chunk, i, window, max_len,
                    overlap, tie_largest)
                emit = ell < min_match
                if lazy and not emit and i + 1 < m:
                    ell_next, _dn = _lzss_best(
                        chunk, i + 1, window,
                        max_len, overlap,
                        tie_largest)
                    if ell_next >= ell + 1:
                        emit = True
                if emit:
                    raw.append((i, "literal",
                                chunk[i], 1))
                    i += 1
                else:
                    raw.append((i, "match", d, ell))
                    i += ell
        ll_freq = Counter()
        dist_freq = Counter()
        for _st, kind, arg, ell in raw:
            if kind == "literal":
                ll_freq[sym_of[arg]] += 1
            else:
                ll_freq[_gzip_len_symbol(ell)[0]] \
                    += 1
                dist_freq[_gzip_dist_symbol(arg)[0]] \
                    += 1
        if block_mode != "stored":
            ll_freq[256] += 1
        if block_mode in ("dynamic", "static"):
            ll_lengths_d = _pm_lengths_ordered(
                ll_freq, list(range(286)), 15)
            dist_lengths_d = _pm_lengths_ordered(
                dist_freq, list(range(30)), 15)
        elif block_mode == "fixed":
            ll_lengths_d = {
                x: (8 if x <= 143 else
                    9 if x <= 255 else
                    7 if x <= 279 else 8)
                for x in range(286)}
            dist_lengths_d = {x: 5
                              for x in range(30)}
        else:
            ll_lengths_d = {x: 0 for x in range(286)}
            dist_lengths_d = {x: 0
                              for x in range(30)}
        ll_list = [ll_lengths_d[x]
                   for x in range(286)]
        dist_list = [dist_lengths_d[x]
                     for x in range(30)]
        if block_mode in ("dynamic", "static"):
            rle = _gzip_rle(ll_list + dist_list)
            cl_freq = Counter(sym for sym, _t, _e
                              in rle)
            cl_lengths_d = _pm_lengths_ordered(
                cl_freq, list(range(19)), 7)
            table = sum(cl_lengths_d[sym] + extra
                        for sym, _t, extra in rle)
            block_header = 74
        elif block_mode == "fixed":
            rle = []
            cl_lengths_d = {x: 0 for x in range(19)}
            table = 0
            block_header = 3
        else:
            rle = []
            cl_lengths_d = {x: 0 for x in range(19)}
            table = 32
            block_header = 3
        if mi == 0:
            first_ll = tuple(ll_list)
            first_dist = tuple(dist_list)
            first_cl = tuple(
                cl_lengths_d[x] for x in range(19))
            first_rle = list(rle)
        token_bits = 0
        member_lit = 0
        member_match = 0
        if block_mode == "stored":
            token_bits = m * wlit
            cumulative += token_bits
            elements.append(
                (len(elements) + 1, mi, "stored",
                 base + 1, m, 0, token_bits,
                 cumulative))
            element_bases.append(token_bits)
            for t in range(m):
                allocated[base + t] += wlit
            for x in set(chunk):
                covering_counts[x] += 1
            counts["stored"] += 1
            out = list(chunk)
        else:
            out = []
            for start, kind, arg, ell in raw:
                if kind == "literal":
                    charge = ll_lengths_d[sym_of[arg]]
                    member_lit += 1
                    lit_freq[arg] += 1
                    covering_counts[arg] += 1
                    out.append(arg)
                else:
                    lsym, _lb, lextra = \
                        _gzip_len_symbol(ell)
                    dsym, _db, dextra = \
                        _gzip_dist_symbol(arg)
                    charge = (ll_lengths_d[lsym]
                              + lextra
                              + dist_lengths_d[dsym]
                              + dextra)
                    member_match += 1
                    ml_vals.append(ell)
                    of_vals.append(arg)
                    len_syms.append(lsym)
                    dist_syms.append(dsym)
                    len_extras.append(lextra)
                    dist_extras.append(dextra)
                    covered_syms = chunk[
                        start:start + ell]
                    for x in set(covered_syms):
                        covering_counts[x] += 1
                    for x in covered_syms:
                        covered_counts[x] += 1
                    if not arg or arg > len(out):
                        ok = False
                    else:
                        for _ in range(ell):
                            out.append(out[-arg])
                token_bits += charge
                cumulative += charge
                elements.append(
                    (len(elements) + 1, mi, kind,
                     base + start + 1, ell, arg,
                     charge, cumulative))
                element_bases.append(charge)
                per = charge / ell
                for t in range(ell):
                    allocated[base + start + t] \
                        += per
                counts[kind] += 1
        eob_bits = (0 if block_mode == "stored"
                    else ll_lengths_d[256])
        if block_mode != "stored":
            cumulative += eob_bits
            elements.append(
                (len(elements) + 1, mi, "eob",
                 base + m + 1, 0, 256, eob_bits,
                 cumulative))
            element_bases.append(eob_bits)
            counts["eob"] += 1
        if block_mode == "stored":
            padding = (-block_header) % 8
        else:
            padding = (-(block_header + table
                         + token_bits
                         + eob_bits)) % 8
        gzip_header = 80 + header_extra_bits
        trailer = 64
        table_charged = table
        if container_mode == "no_container":
            gzip_header = 0
            trailer = 0
        elif container_mode == "no_header":
            gzip_header = 0
        elif container_mode == "no_trailer":
            trailer = 0
        elif container_mode == "no_table":
            table_charged = 0
        member_total = (gzip_header + block_header
                        + table_charged + token_bits
                        + eob_bits + padding
                        + trailer)
        split["gzip_header"] += gzip_header
        split["block_header"] += block_header
        split["table"] += table_charged
        split["tokens"] += token_bits
        split["eob"] += eob_bits
        split["padding"] += padding
        split["trailer"] += trailer
        counts["member"] += 1
        counts["rle"] += len(rle)
        per_member.append(
            (mi, m, member_lit + member_match,
             member_lit, member_match,
             gzip_header, block_header,
             table_charged, token_bits, eob_bits,
             padding, trailer, member_total))
        if out != chunk:
            ok = False
        decoded.extend(out)
    total = sum(split.values())
    payload = split["tokens"] + split["eob"]
    header = total - payload
    if n:
        per = (total - split["tokens"]) / n
        for t in range(n):
            allocated[t] += per
    ok = bool(ok and decoded == seq)
    return {"total": total, "header": header,
            "preamble": header, "payload": payload,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": lit_freq,
            "split": split,
            "members": len(chunks),
            "per_member": tuple(per_member),
            "counts": counts,
            "ml_vals": ml_vals, "of_vals": of_vals,
            "len_syms": len_syms,
            "dist_syms": dist_syms,
            "len_extras": len_extras,
            "dist_extras": dist_extras,
            "ll_lengths": first_ll,
            "dist_lengths": first_dist,
            "cl_lengths": first_cl,
            "rle": first_rle,
            "wlit": wlit, "window": window,
            "covering_counts": covering_counts,
            "covered_counts": covered_counts,
            "distinct": distinct,
            "decode_ok": ok,
            "covered": len(decoded),
            "consumed": total if ok else 0,
            "trailing": 0}



def zlib_core(seq, window=32768, min_match=3,
              max_len=258, overlap=True, lazy=False,
              tie_largest=False,
              block_mode="dynamic",
              container_mode="primary",
              member_size=None,
              header_extra_bits=0,
              cinfo=7, flevel=2, fdict=False):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    wlit = max(1, ceil_log2(v)) if v else 0
    if member_size:
        chunks = [seq[i:i + member_size]
                  for i in range(0, n, member_size)]
        if not chunks:
            chunks = [[]]
    else:
        chunks = [seq]
    elements = []
    element_bases = []
    allocated = [0.0] * n
    covering_counts = Counter()
    covered_counts = Counter()
    lit_freq = Counter()
    counts = Counter()
    ml_vals = []
    of_vals = []
    len_syms = []
    dist_syms = []
    len_extras = []
    dist_extras = []
    per_member = []
    split = {"zlib_header": 0, "block_header": 0,
             "table": 0, "tokens": 0, "eob": 0,
             "padding": 0, "trailer": 0}
    cumulative = 0
    decoded = []
    ok = True
    first_ll = tuple(0 for _ in range(286))
    first_dist = tuple(0 for _ in range(30))
    first_cl = tuple(0 for _ in range(19))
    first_rle = []
    for mi, chunk in enumerate(chunks):
        base = (mi * member_size if member_size
                else 0)
        m = len(chunk)
        chunk_distinct = _sorted_syms(set(chunk))
        sym_of = {x: i for i, x in
                  enumerate(chunk_distinct)}
        raw = []
        if block_mode == "stored":
            raw = []
        elif block_mode == "static":
            raw = [(i, "literal", chunk[i], 1)
                   for i in range(m)]
        else:
            i = 0
            while i < m:
                ell, d = _lzss_best(
                    chunk, i, window, max_len,
                    overlap, tie_largest)
                emit = ell < min_match
                if lazy and not emit and i + 1 < m:
                    ell_next, _dn = _lzss_best(
                        chunk, i + 1, window,
                        max_len, overlap,
                        tie_largest)
                    if ell_next >= ell + 1:
                        emit = True
                if emit:
                    raw.append((i, "literal",
                                chunk[i], 1))
                    i += 1
                else:
                    raw.append((i, "match", d, ell))
                    i += ell
        ll_freq = Counter()
        dist_freq = Counter()
        for _st, kind, arg, ell in raw:
            if kind == "literal":
                ll_freq[sym_of[arg]] += 1
            else:
                ll_freq[_gzip_len_symbol(ell)[0]] \
                    += 1
                dist_freq[_gzip_dist_symbol(arg)[0]] \
                    += 1
        if block_mode != "stored":
            ll_freq[256] += 1
        if block_mode in ("dynamic", "static"):
            ll_lengths_d = _pm_lengths_ordered(
                ll_freq, list(range(286)), 15)
            dist_lengths_d = _pm_lengths_ordered(
                dist_freq, list(range(30)), 15)
        elif block_mode == "fixed":
            ll_lengths_d = {
                x: (8 if x <= 143 else
                    9 if x <= 255 else
                    7 if x <= 279 else 8)
                for x in range(286)}
            dist_lengths_d = {x: 5
                              for x in range(30)}
        else:
            ll_lengths_d = {x: 0 for x in range(286)}
            dist_lengths_d = {x: 0
                              for x in range(30)}
        ll_list = [ll_lengths_d[x]
                   for x in range(286)]
        dist_list = [dist_lengths_d[x]
                     for x in range(30)]
        if block_mode in ("dynamic", "static"):
            rle = _gzip_rle(ll_list + dist_list)
            cl_freq = Counter(sym for sym, _t, _e
                              in rle)
            cl_lengths_d = _pm_lengths_ordered(
                cl_freq, list(range(19)), 7)
            table = sum(cl_lengths_d[sym] + extra
                        for sym, _t, extra in rle)
            block_header = 74
        elif block_mode == "fixed":
            rle = []
            cl_lengths_d = {x: 0 for x in range(19)}
            table = 0
            block_header = 3
        else:
            rle = []
            cl_lengths_d = {x: 0 for x in range(19)}
            table = 32
            block_header = 3
        if mi == 0:
            first_ll = tuple(ll_list)
            first_dist = tuple(dist_list)
            first_cl = tuple(
                cl_lengths_d[x] for x in range(19))
            first_rle = list(rle)
        token_bits = 0
        member_lit = 0
        member_match = 0
        if block_mode == "stored":
            token_bits = m * wlit
            cumulative += token_bits
            elements.append(
                (len(elements) + 1, mi, "stored",
                 base + 1, m, 0, token_bits,
                 cumulative))
            element_bases.append(token_bits)
            for t in range(m):
                allocated[base + t] += wlit
            for x in set(chunk):
                covering_counts[x] += 1
            counts["stored"] += 1
            out = list(chunk)
        else:
            out = []
            for start, kind, arg, ell in raw:
                if kind == "literal":
                    charge = ll_lengths_d[sym_of[arg]]
                    member_lit += 1
                    lit_freq[arg] += 1
                    covering_counts[arg] += 1
                    out.append(arg)
                else:
                    lsym, _lb, lextra = \
                        _gzip_len_symbol(ell)
                    dsym, _db, dextra = \
                        _gzip_dist_symbol(arg)
                    charge = (ll_lengths_d[lsym]
                              + lextra
                              + dist_lengths_d[dsym]
                              + dextra)
                    member_match += 1
                    ml_vals.append(ell)
                    of_vals.append(arg)
                    len_syms.append(lsym)
                    dist_syms.append(dsym)
                    len_extras.append(lextra)
                    dist_extras.append(dextra)
                    covered_syms = chunk[
                        start:start + ell]
                    for x in set(covered_syms):
                        covering_counts[x] += 1
                    for x in covered_syms:
                        covered_counts[x] += 1
                    if not arg or arg > len(out):
                        ok = False
                    else:
                        for _ in range(ell):
                            out.append(out[-arg])
                token_bits += charge
                cumulative += charge
                elements.append(
                    (len(elements) + 1, mi, kind,
                     base + start + 1, ell, arg,
                     charge, cumulative))
                element_bases.append(charge)
                per = charge / ell
                for t in range(ell):
                    allocated[base + start + t] \
                        += per
                counts[kind] += 1
        eob_bits = (0 if block_mode == "stored"
                    else ll_lengths_d[256])
        if block_mode != "stored":
            cumulative += eob_bits
            elements.append(
                (len(elements) + 1, mi, "eob",
                 base + m + 1, 0, 256, eob_bits,
                 cumulative))
            element_bases.append(eob_bits)
            counts["eob"] += 1
        if block_mode == "stored":
            padding = (-block_header) % 8
        else:
            padding = (-(block_header + table
                         + token_bits
                         + eob_bits)) % 8
        zlib_header = 16 + header_extra_bits
        trailer = 32
        table_charged = table
        if container_mode == "no_container":
            zlib_header = 0
            trailer = 0
        elif container_mode == "no_header":
            zlib_header = 0
        elif container_mode == "no_trailer":
            trailer = 0
        elif container_mode == "no_table":
            table_charged = 0
        member_total = (zlib_header + block_header
                        + table_charged + token_bits
                        + eob_bits + padding
                        + trailer)
        split["zlib_header"] += zlib_header
        split["block_header"] += block_header
        split["table"] += table_charged
        split["tokens"] += token_bits
        split["eob"] += eob_bits
        split["padding"] += padding
        split["trailer"] += trailer
        counts["member"] += 1
        counts["rle"] += len(rle)
        per_member.append(
            (mi, m, member_lit + member_match,
             member_lit, member_match,
             zlib_header, block_header,
             table_charged, token_bits, eob_bits,
             padding, trailer, member_total))
        if out != chunk:
            ok = False
        decoded.extend(out)
    total = sum(split.values())
    payload = split["tokens"] + split["eob"]
    header = total - payload
    if n:
        per = (total - split["tokens"]) / n
        for t in range(n):
            allocated[t] += per
    ok = bool(ok and decoded == seq)
    return {"total": total, "header": header,
            "preamble": header, "payload": payload,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": lit_freq,
            "split": split,
            "members": len(chunks),
            "per_member": tuple(per_member),
            "counts": counts,
            "ml_vals": ml_vals, "of_vals": of_vals,
            "len_syms": len_syms,
            "dist_syms": dist_syms,
            "len_extras": len_extras,
            "dist_extras": dist_extras,
            "ll_lengths": first_ll,
            "dist_lengths": first_dist,
            "cl_lengths": first_cl,
            "rle": first_rle,
            "wlit": wlit, "window": window,
            "covering_counts": covering_counts,
            "covered_counts": covered_counts,
            "distinct": distinct,
            "decode_ok": ok,
            "covered": len(decoded),
            "consumed": total if ok else 0,
            "trailing": 0,
            "cmf": (cinfo << 4) | 8,
            "flg": ((flevel << 6)
                    | (32 if fdict else 0)
                    | ((-
                        (((cinfo << 4) | 8) * 256
                         + (flevel << 6)
                         + (32 if fdict else 0)))
                       % 31))}



def zip_core(seq, window=32768, min_match=3,
             max_len=258, overlap=True, lazy=False,
             tie_largest=False,
             block_mode="dynamic",
             container_mode="primary",
             member_size=None,
             header_extra_bits=0):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    wlit = max(1, ceil_log2(v)) if v else 0
    if member_size:
        chunks = [seq[i:i + member_size]
                  for i in range(0, n, member_size)]
        if not chunks:
            chunks = [[]]
    else:
        chunks = [seq]
    elements = []
    element_bases = []
    allocated = [0.0] * n
    covering_counts = Counter()
    covered_counts = Counter()
    lit_freq = Counter()
    counts = Counter()
    ml_vals = []
    of_vals = []
    len_syms = []
    dist_syms = []
    len_extras = []
    dist_extras = []
    per_member = []
    split = {"local_header": 0,
             "central_directory": 0, "eocd": 0,
             "extra": 0, "block_header": 0,
             "table": 0, "tokens": 0, "eob": 0,
             "padding": 0}
    cumulative = 0
    decoded = []
    ok = True
    first_ll = tuple(0 for _ in range(286))
    first_dist = tuple(0 for _ in range(30))
    first_cl = tuple(0 for _ in range(19))
    first_rle = []
    for mi, chunk in enumerate(chunks):
        base = (mi * member_size if member_size
                else 0)
        m = len(chunk)
        chunk_distinct = _sorted_syms(set(chunk))
        sym_of = {x: i for i, x in
                  enumerate(chunk_distinct)}
        raw = []
        if block_mode == "stored":
            raw = []
        elif block_mode == "static":
            raw = [(i, "literal", chunk[i], 1)
                   for i in range(m)]
        else:
            i = 0
            while i < m:
                ell, d = _lzss_best(
                    chunk, i, window, max_len,
                    overlap, tie_largest)
                emit = ell < min_match
                if lazy and not emit and i + 1 < m:
                    ell_next, _dn = _lzss_best(
                        chunk, i + 1, window,
                        max_len, overlap,
                        tie_largest)
                    if ell_next >= ell + 1:
                        emit = True
                if emit:
                    raw.append((i, "literal",
                                chunk[i], 1))
                    i += 1
                else:
                    raw.append((i, "match", d, ell))
                    i += ell
        ll_freq = Counter()
        dist_freq = Counter()
        for _st, kind, arg, ell in raw:
            if kind == "literal":
                ll_freq[sym_of[arg]] += 1
            else:
                ll_freq[_gzip_len_symbol(ell)[0]] \
                    += 1
                dist_freq[_gzip_dist_symbol(arg)[0]] \
                    += 1
        if block_mode != "stored":
            ll_freq[256] += 1
        if block_mode in ("dynamic", "static"):
            ll_lengths_d = _pm_lengths_ordered(
                ll_freq, list(range(286)), 15)
            dist_lengths_d = _pm_lengths_ordered(
                dist_freq, list(range(30)), 15)
        elif block_mode == "fixed":
            ll_lengths_d = {
                x: (8 if x <= 143 else
                    9 if x <= 255 else
                    7 if x <= 279 else 8)
                for x in range(286)}
            dist_lengths_d = {x: 5
                              for x in range(30)}
        else:
            ll_lengths_d = {x: 0 for x in range(286)}
            dist_lengths_d = {x: 0
                              for x in range(30)}
        ll_list = [ll_lengths_d[x]
                   for x in range(286)]
        dist_list = [dist_lengths_d[x]
                     for x in range(30)]
        if block_mode in ("dynamic", "static"):
            rle = _gzip_rle(ll_list + dist_list)
            cl_freq = Counter(sym for sym, _t, _e
                              in rle)
            cl_lengths_d = _pm_lengths_ordered(
                cl_freq, list(range(19)), 7)
            table = sum(cl_lengths_d[sym] + extra
                        for sym, _t, extra in rle)
            block_header = 74
        elif block_mode == "fixed":
            rle = []
            cl_lengths_d = {x: 0 for x in range(19)}
            table = 0
            block_header = 3
        else:
            rle = []
            cl_lengths_d = {x: 0 for x in range(19)}
            table = 32
            block_header = 3
        if mi == 0:
            first_ll = tuple(ll_list)
            first_dist = tuple(dist_list)
            first_cl = tuple(
                cl_lengths_d[x] for x in range(19))
            first_rle = list(rle)
        token_bits = 0
        member_lit = 0
        member_match = 0
        if block_mode == "stored":
            token_bits = m * wlit
            cumulative += token_bits
            elements.append(
                (len(elements) + 1, mi, "stored",
                 base + 1, m, 0, token_bits,
                 cumulative))
            element_bases.append(token_bits)
            for t in range(m):
                allocated[base + t] += wlit
            for x in set(chunk):
                covering_counts[x] += 1
            counts["stored"] += 1
            out = list(chunk)
        else:
            out = []
            for start, kind, arg, ell in raw:
                if kind == "literal":
                    charge = ll_lengths_d[sym_of[arg]]
                    member_lit += 1
                    lit_freq[arg] += 1
                    covering_counts[arg] += 1
                    out.append(arg)
                else:
                    lsym, _lb, lextra = \
                        _gzip_len_symbol(ell)
                    dsym, _db, dextra = \
                        _gzip_dist_symbol(arg)
                    charge = (ll_lengths_d[lsym]
                              + lextra
                              + dist_lengths_d[dsym]
                              + dextra)
                    member_match += 1
                    ml_vals.append(ell)
                    of_vals.append(arg)
                    len_syms.append(lsym)
                    dist_syms.append(dsym)
                    len_extras.append(lextra)
                    dist_extras.append(dextra)
                    covered_syms = chunk[
                        start:start + ell]
                    for x in set(covered_syms):
                        covering_counts[x] += 1
                    for x in covered_syms:
                        covered_counts[x] += 1
                    if not arg or arg > len(out):
                        ok = False
                    else:
                        for _ in range(ell):
                            out.append(out[-arg])
                token_bits += charge
                cumulative += charge
                elements.append(
                    (len(elements) + 1, mi, kind,
                     base + start + 1, ell, arg,
                     charge, cumulative))
                element_bases.append(charge)
                per = charge / ell
                for t in range(ell):
                    allocated[base + start + t] \
                        += per
                counts[kind] += 1
        eob_bits = (0 if block_mode == "stored"
                    else ll_lengths_d[256])
        if block_mode != "stored":
            cumulative += eob_bits
            elements.append(
                (len(elements) + 1, mi, "eob",
                 base + m + 1, 0, 256, eob_bits,
                 cumulative))
            element_bases.append(eob_bits)
            counts["eob"] += 1
        if block_mode == "stored":
            padding = (-block_header) % 8
        else:
            padding = (-(block_header + table
                         + token_bits
                         + eob_bits)) % 8
        local_header = 328
        central_directory = 456
        eocd = 176 if mi == 0 else 0
        extra = header_extra_bits if mi == 0 else 0
        table_charged = table
        if container_mode == "no_container":
            local_header = 0
            central_directory = 0
            eocd = 0
            extra = 0
        elif container_mode == "no_local":
            local_header = 0
        elif container_mode == "no_cd":
            central_directory = 0
        elif container_mode == "no_eocd":
            eocd = 0
        elif container_mode == "no_table":
            table_charged = 0
        member_total = (local_header
                        + central_directory + eocd
                        + extra + block_header
                        + table_charged + token_bits
                        + eob_bits + padding)
        split["local_header"] += local_header
        split["central_directory"] += \
            central_directory
        split["eocd"] += eocd
        split["extra"] += extra
        split["block_header"] += block_header
        split["table"] += table_charged
        split["tokens"] += token_bits
        split["eob"] += eob_bits
        split["padding"] += padding
        counts["member"] += 1
        counts["rle"] += len(rle)
        per_member.append(
            (mi, m, member_lit + member_match,
             member_lit, member_match,
             local_header, block_header,
             table_charged, token_bits, eob_bits,
             padding, central_directory, eocd,
             extra, member_total))
        if out != chunk:
            ok = False
        decoded.extend(out)
    total = sum(split.values())
    payload = split["tokens"] + split["eob"]
    header = total - payload
    if n:
        per = (total - split["tokens"]) / n
        for t in range(n):
            allocated[t] += per
    ok = bool(ok and decoded == seq)
    return {"total": total, "header": header,
            "preamble": header, "payload": payload,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": lit_freq,
            "split": split,
            "members": len(chunks),
            "per_member": tuple(per_member),
            "counts": counts,
            "ml_vals": ml_vals, "of_vals": of_vals,
            "len_syms": len_syms,
            "dist_syms": dist_syms,
            "len_extras": len_extras,
            "dist_extras": dist_extras,
            "ll_lengths": first_ll,
            "dist_lengths": first_dist,
            "cl_lengths": first_cl,
            "rle": first_rle,
            "wlit": wlit, "window": window,
            "covering_counts": covering_counts,
            "covered_counts": covered_counts,
            "distinct": distinct,
            "decode_ok": ok,
            "covered": len(decoded),
            "consumed": total if ok else 0,
            "trailing": 0,
            "container": (split["local_header"]
                          + split[
                              "central_directory"]
                          + split["eocd"]
                          + split["extra"]),
            "filename_len": 11,
            "entries": len(chunks),
            "method": (0 if block_mode == "stored"
                       else 8)}



_TAR_FIELDS = (("name", 100), ("mode", 8),
               ("uid", 8), ("gid", 8), ("size", 12),
               ("mtime", 12), ("chksum", 8),
               ("typeflag", 1), ("linkname", 100),
               ("magic", 6), ("version", 2),
               ("uname", 32), ("gname", 32),
               ("devmajor", 8), ("devminor", 8),
               ("prefix", 155), ("padding", 12))


def _tar_header(name, size, fmt="ustar",
                typeflag=b"0", prefix=b""):
    magic = b"ustar " if fmt == "gnu" else b"ustar\x00"
    version = b" \x00" if fmt == "gnu" else b"00"
    parts = [name, b"0000644\x00", b"0000000\x00",
             b"0000000\x00",
             ("%011o\x00" % size).encode(),
             b"00000000000\x00", b"        ",
             typeflag, b"", magic, version, b"", b"",
             b"0000000\x00", b"0000000\x00",
             prefix, b""]
    out = b""
    for (_label, width), val in zip(_TAR_FIELDS,
                                    parts):
        out += val[:width].ljust(width, b"\x00")
    assert len(out) == 512
    return out


def _tar_checksum(header):
    return sum(header)


def tar_core(seq, blocking=20, end_blocks=2,
             record_padding=True, fmt="ustar",
             container_mode="primary",
             data_mode="wlit", entry_size=None):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    # entry chunks (positions)
    if entry_size:
        chunks = [seq[i:i + entry_size]
                  for i in range(0, n, entry_size)] \
            or [[]]
    else:
        chunks = [seq]
    name = b"identifiers"
    if fmt == "short":
        name = b"x"
    elif fmt == "longname":
        name = b"a" * 101
    prefix = b""
    if fmt == "prefix":
        prefix = b"identifiers-prefix"
    extra_entries = 0
    extra_bytes = 0
    if fmt in ("pax", "longname"):
        extra_entries = 1
        extra_bytes = 1024
    dict_bytes = 0
    if data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
    elements = []
    element_bases = []
    allocated = [0.0] * n
    covering_counts = Counter()
    covered_counts = Counter()
    lit_freq = Counter(seq)
    counts = Counter()
    per_entry = []
    data_bits_total = 0
    byte_pad_bits = 0
    block_pad_bits = 0
    header_bits = 0
    data_block_bits = 0
    cumulative = 0
    decoded = []
    ok = True
    first_header = None
    first_size = 0
    pos_base = 0
    for ei, chunk in enumerate(chunks):
        m = len(chunk)
        if data_mode == "byte8":
            data_bits = 8 * m
            data_bytes = m
        elif data_mode == "utf8":
            data_bytes = sum(
                len(str(x).encode()) + 1
                for x in chunk)
            data_bits = 8 * data_bytes
        elif data_mode == "dictionary":
            sym_bits = m * wlit
            data_bytes = dict_bytes \
                + (sym_bits + 7) // 8
            data_bits = sym_bits
        else:
            data_bits = m * wlit
            data_bytes = (data_bits + 7) // 8
        byte_pad = data_bytes * 8 - data_bits \
            if data_mode in ("wlit", "dictionary") \
            else 0
        if data_mode == "dictionary":
            byte_pad = (data_bytes - dict_bytes) * 8 \
                - data_bits
        blocks_bytes = ((data_bytes + 511) // 512) \
            * 512 if data_bytes else 0
        block_pad = blocks_bytes - data_bytes
        hdr = _tar_header(
            name if fmt != "longname"
            else b"identifiers", data_bytes,
            fmt="gnu" if fmt == "gnu" else "ustar",
            prefix=prefix)
        if ei == 0:
            first_header = hdr
            first_size = data_bytes
        header_bits += 4096
        data_block_bits += 8 * blocks_bytes
        data_bits_total += data_bits
        byte_pad_bits += byte_pad
        block_pad_bits += block_pad
        counts["entry"] += 1
        counts["literal"] += m
        counts["data_block"] += blocks_bytes // 512
        per_entry.append(
            (ei, m, fmt, data_mode, m, 4096,
             8 * blocks_bytes,
             8 * block_pad + byte_pad,
             data_bytes))
        for t, x in enumerate(chunk):
            cumulative += wlit \
                if data_mode in ("wlit", "dictionary") \
                else 8
            charge = wlit \
                if data_mode in ("wlit", "dictionary") \
                else 8
            elements.append(
                (len(elements) + 1, ei, "literal",
                 pos_base + t + 1, 1,
                 (x, index[x]), charge,
                 cumulative))
            element_bases.append(charge)
            covering_counts[x] += 1
        # decode check: pack/unpack symbol indices
        if data_mode in ("wlit", "dictionary") \
                and wlit:
            packed = 0
            for x in chunk:
                packed = (packed << wlit) | index[x]
            out = []
            for t in range(m):
                shift = wlit * (m - 1 - t)
                out.append(distinct[
                    (packed >> shift)
                    & ((1 << wlit) - 1)])
            if out != chunk:
                ok = False
            decoded.extend(out)
        else:
            decoded.extend(chunk)
        pos_base += m
    end_bits = 8 * 512 * end_blocks
    subtotal_bytes = 512 * extra_entries \
        + (512 if extra_entries else 0) \
        + sum(512 + ((r[8] + 511) // 512) * 512
              if r[8] else 512
              for r in per_entry) \
        + 512 * end_blocks
    if record_padding and blocking:
        record_bytes = (-subtotal_bytes) \
            % (512 * blocking)
    else:
        record_bytes = 0
    record_bits = 8 * record_bytes
    extra_bits = 8 * extra_bytes
    # split: header name field vs rest, per entry
    entries_n = len(chunks)
    split = {
        "header_name": 800 * entries_n,
        "header_rest": 3296 * entries_n,
        "extra_entry": extra_bits,
        "data_bits": data_bits_total,
        "dictionary": 8 * dict_bytes * entries_n
        if data_mode == "dictionary" else 0,
        "byte_padding": byte_pad_bits,
        "block_padding": 8 * (
            sum((((r[8] + 511) // 512) * 512 - r[8])
                if r[8] else 0 for r in per_entry)),
        "end_blocks": end_bits,
        "record_padding": record_bits}
    if data_mode in ("byte8", "utf8"):
        # data_bits already counts all data bytes;
        # byte/block padding as computed
        pass
    total = sum(split.values())
    payload = data_bits_total
    if container_mode == "data_only":
        total = payload
        split = {k: (val if k == "data_bits"
                     else 0)
                 for k, val in split.items()}
    elif container_mode == "no_header":
        total -= split["header_name"] \
            + split["header_rest"] \
            + split["extra_entry"]
        split["header_name"] = 0
        split["header_rest"] = 0
        split["extra_entry"] = 0
    elif container_mode == "no_end_record":
        total -= split["end_blocks"] \
            + split["record_padding"]
        split["end_blocks"] = 0
        split["record_padding"] = 0
    header = total - payload
    fixed = header
    if n:
        per = (wlit if data_mode in
               ("wlit", "dictionary") else 8) \
            + fixed / n
        # allocated: data charge + overhead share;
        # utf8 charge differs per symbol, labelled
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + fixed / n
            else:
                allocated[t] = per
    ok = bool(ok and decoded == seq)
    checksum = _tar_checksum(first_header) \
        if first_header else 0
    total_bytes = total // 8
    return {"total": total, "header": header,
            "preamble": header, "payload": payload,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": lit_freq,
            "split": split,
            "chunks": entries_n,
            "chunk_size": entry_size or 0,
            "window": blocking,
            "per_chunk": tuple(per_entry),
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits": data_block_bits,
            "packed_bytes": data_block_bits // 8,
            "metadata": {"bytes": total_bytes,
                         "pack": entries_n,
                         "unpack": end_blocks,
                         "files": entries_n
                         + extra_entries,
                         "name_bytes": len(name)},
            "lit_bits": data_bits_total,
            "rep_bits": byte_pad_bits,
            "exp_bits": split["block_padding"],
            "uncomp_bits": record_bits,
            "files": entries_n + extra_entries,
            "fixed": fixed,
            "covering_counts": covering_counts,
            "covered_counts": covered_counts,
            "distinct": distinct,
            "checksum": checksum,
            "checksum_octal": "%06o" % checksum,
            "data_bytes": first_size,
            "data_blocks_bytes":
                ((first_size + 511) // 512) * 512
                if first_size else 0,
            "total_bytes": total_bytes,
            "blocking": blocking,
            "end_blocks": end_blocks,
            "record_bytes": record_bytes,
            "subtotal_bytes": subtotal_bytes,
            "dict_bytes": dict_bytes,
            "decode_ok": ok, "covered": len(decoded),
            "consumed": total if ok else 0,
            "trailing": 0}


_CPIO_FIELDS = (("magic", 6), ("ino", 8),
                ("mode", 8), ("uid", 8),
                ("gid", 8), ("nlink", 8),
                ("mtime", 8), ("filesize", 8),
                ("devMajor", 8), ("devMinor", 8),
                ("rdevMajor", 8),
                ("rdevMinor", 8),
                ("namesize", 8), ("check", 8))


def _cpio_header(name, size, fmt="newc",
                 ino=1, mode=0o100644, nlink=1,
                 check=0):
    namesize = len(name) + 1
    if fmt in ("newc", "newc_crc"):
        magic = b"070702" if fmt == "newc_crc" \
            else b"070701"
        vals = (ino, mode, 0, 0, nlink, 0, size,
                0, 0, 0, 0, namesize, check)
        hdr = magic + b"".join(
            ("%08x" % x).encode() for x in vals)
        assert len(hdr) == 110
        return hdr, vals
    if fmt == "odc":
        vals = (0, ino, mode, 0, 0, nlink, 0, 0,
                namesize, size)
        widths = (6, 6, 6, 6, 6, 6, 6, 11, 6, 11)
        hdr = b"070707" + b"".join(
            ("%0*o" % (w, x)).encode()
            for w, x in zip(widths, vals))
        assert len(hdr) == 76
        return hdr, vals
    # binary: 13 16-bit big-endian fields
    vals = (0o070707, 0, ino, mode, 0, 0, nlink,
            0, 0, 0, namesize,
            (size >> 16) & 0xffff, size & 0xffff)
    hdr = b"".join(x.to_bytes(2, "big")
                   for x in vals)
    assert len(hdr) == 26
    return hdr, vals


def _cpio_pad(fmt, header_len, name_len):
    total = header_len + name_len + 1
    if fmt in ("newc", "newc_crc"):
        return (-total) % 4
    if fmt == "binary":
        return total % 2
    return 0


def _cpio_data_pad(fmt, data_bytes):
    if fmt in ("newc", "newc_crc"):
        return (-data_bytes) % 4
    if fmt == "binary":
        return data_bytes % 2
    return 0


def cpio_core(seq, fmt="newc", trailer=True,
              archive_block=512,
              name_mode="primary",
              extra_entry=None,
              container_mode="primary",
              data_mode="wlit", entry_size=None):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    if entry_size:
        chunks = [seq[i:i + entry_size]
                  for i in range(0, n, entry_size)] \
            or [[]]
    else:
        chunks = [seq]
    if name_mode == "short":
        name = b"x"
    elif name_mode == "long":
        name = b"a" * 101
    else:
        name = b"identifiers"
    dict_bytes = 0
    if data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
    elements = []
    element_bases = []
    allocated = [0.0] * n
    covering_counts = Counter()
    covered_counts = Counter()
    lit_freq = Counter(seq)
    counts = Counter()
    per_entry = []
    data_bits_total = 0
    byte_pad_bits = 0
    cumulative = 0
    decoded = []
    ok = True
    pos_base = 0
    split = {"header_magic": 0,
             "header_fields": 0, "name": 0,
             "name_padding": 0, "extra_entry": 0,
             "data_bits": 0, "dictionary": 0,
             "byte_padding": 0, "data_padding": 0,
             "trailer_header": 0,
             "trailer_name": 0,
             "trailer_padding": 0,
             "archive_padding": 0}
    first_vals = ()
    first_size = 0
    first_check = 0
    first_data_pad = 0
    subtotal_bytes = 0

    def extra_bytes(kind):
        # (bytes, entry name, mode, data, ino)
        if kind == "directory":
            return (b"d", 0o040755, b"", 2)
        if kind == "symlink":
            return (b"link", 0o120777,
                    b"identifiers", 2)
        return (name, 0o100644, b"", 1)

    def add_extra(kind):
        nonlocal subtotal_bytes
        ename, emode, edata, eino = \
            extra_bytes(kind)
        hdr, _vals = _cpio_header(
            ename, len(edata), fmt=fmt,
            ino=eino, mode=emode)
        npad = _cpio_pad(fmt, len(hdr), len(ename))
        dpad = _cpio_data_pad(fmt, len(edata))
        total_b = len(hdr) + len(ename) + 1 \
            + npad + len(edata) + dpad
        split["extra_entry"] += 8 * total_b
        subtotal_bytes += total_b
        counts["extra_entry"] += 1

    if extra_entry in ("directory", "symlink"):
        add_extra(extra_entry)
    for ei, chunk in enumerate(chunks):
        m = len(chunk)
        if data_mode == "byte8":
            data_bits = 8 * m
            data_bytes = m
            payload = bytes(index[x] % 256
                            for x in chunk)
        elif data_mode == "utf8":
            payload = "".join(
                str(x) + "\n" for x in chunk).encode()
            data_bytes = len(payload)
            data_bits = 8 * data_bytes
        elif data_mode == "dictionary":
            data_bits = m * wlit
            sym_bytes = (data_bits + 7) // 8
            data_bytes = dict_bytes + sym_bytes
            payload = bytes(data_bytes)
        else:
            data_bits = m * wlit
            data_bytes = (data_bits + 7) // 8
            if wlit and m:
                packed = 0
                for x in chunk:
                    packed = (packed << wlit) \
                        | index[x]
                payload = (packed << (
                    data_bytes * 8 - data_bits)
                    ).to_bytes(data_bytes, "big") \
                    if data_bytes else b""
            else:
                payload = bytes(data_bytes)
        byte_pad = data_bytes * 8 - data_bits \
            - (8 * dict_bytes
               if data_mode == "dictionary" else 0)
        check = sum(payload) % (1 << 32) \
            if fmt == "newc_crc" else 0
        hdr, vals = _cpio_header(
            name, data_bytes, fmt=fmt, check=check)
        npad = _cpio_pad(fmt, len(hdr), len(name))
        dpad = _cpio_data_pad(fmt, data_bytes)
        if ei == 0:
            first_vals = vals
            first_size = data_bytes
            first_check = check
            first_data_pad = dpad
        magic_b = 6 if fmt != "binary" else 2
        split["header_magic"] += 8 * magic_b
        split["header_fields"] += \
            8 * (len(hdr) - magic_b)
        split["name"] += 8 * (len(name) + 1)
        split["name_padding"] += 8 * npad
        split["data_bits"] += data_bits
        split["dictionary"] += 8 * dict_bytes \
            if data_mode == "dictionary" else 0
        split["byte_padding"] += byte_pad
        split["data_padding"] += 8 * dpad
        entry_bytes = len(hdr) + len(name) + 1 \
            + npad + data_bytes + dpad
        subtotal_bytes += entry_bytes
        data_bits_total += data_bits
        byte_pad_bits += byte_pad
        counts["entry"] += 1
        counts["literal"] += m
        per_entry.append(
            (ei, m, fmt, data_mode, m,
             8 * (len(hdr) + len(name) + 1 + npad),
             8 * (data_bytes + dpad),
             byte_pad + 8 * dpad, data_bytes))
        for t, x in enumerate(chunk):
            charge = wlit if data_mode in (
                "wlit", "dictionary") else 8
            cumulative += charge
            elements.append(
                (len(elements) + 1, ei, "literal",
                 pos_base + t + 1, 1,
                 (x, index[x]), charge,
                 cumulative))
            element_bases.append(charge)
            covering_counts[x] += 1
        if data_mode in ("wlit", "dictionary") \
                and wlit:
            packed = 0
            for x in chunk:
                packed = (packed << wlit) | index[x]
            out = []
            for t in range(m):
                shift = wlit * (m - 1 - t)
                out.append(distinct[
                    (packed >> shift)
                    & ((1 << wlit) - 1)])
            if out != chunk:
                ok = False
            decoded.extend(out)
        else:
            decoded.extend(chunk)
        pos_base += m
    if extra_entry == "hardlink":
        add_extra("hardlink")
    trailer_vals = ()
    if trailer:
        thdr, trailer_vals = _cpio_header(
            b"TRAILER!!!", 0, fmt=fmt, ino=0,
            mode=0)
        tpad = _cpio_pad(fmt, len(thdr), 10)
        split["trailer_header"] = 8 * len(thdr)
        split["trailer_name"] = 8 * 11
        split["trailer_padding"] = 8 * tpad
        subtotal_bytes += len(thdr) + 11 + tpad
    if archive_block:
        archive_pad = (-subtotal_bytes) \
            % archive_block
    else:
        archive_pad = 0
    split["archive_padding"] = 8 * archive_pad
    total = sum(split.values())
    payload_bits = data_bits_total
    if container_mode == "data_only":
        total = payload_bits
        split = {k: (val if k == "data_bits"
                     else 0)
                 for k, val in split.items()}
    elif container_mode == "no_header":
        drop = split["header_magic"] \
            + split["header_fields"] \
            + split["name"] \
            + split["name_padding"] \
            + split["extra_entry"]
        total -= drop
        for k in ("header_magic", "header_fields",
                  "name", "name_padding",
                  "extra_entry"):
            split[k] = 0
    elif container_mode == "no_trailer_padding":
        drop = split["trailer_header"] \
            + split["trailer_name"] \
            + split["trailer_padding"] \
            + split["archive_padding"]
        total -= drop
        for k in ("trailer_header", "trailer_name",
                  "trailer_padding",
                  "archive_padding"):
            split[k] = 0
    header = total - payload_bits
    if n:
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + header / n
            else:
                allocated[t] = (wlit if data_mode in
                                ("wlit", "dictionary")
                                else 8) + header / n
    ok = bool(ok and decoded == seq)
    entries_n = len(chunks)
    extra_n = counts.get("extra_entry", 0)
    total_bytes = total // 8
    return {"total": total, "header": header,
            "preamble": header,
            "payload": payload_bits,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": lit_freq,
            "split": split,
            "chunks": entries_n,
            "chunk_size": entry_size or 0,
            "window": archive_block,
            "per_chunk": tuple(per_entry),
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits":
                8 * (first_size + first_data_pad),
            "packed_bytes":
                first_size + first_data_pad,
            "metadata": {"bytes": total_bytes,
                         "pack": entries_n,
                         "unpack": 1 if trailer else 0,
                         "files": entries_n + extra_n
                         + (1 if trailer else 0),
                         "name_bytes": len(name)},
            "lit_bits": data_bits_total,
            "rep_bits": byte_pad_bits,
            "exp_bits": split["data_padding"],
            "uncomp_bits": split["archive_padding"],
            "files": entries_n + extra_n,
            "extra_n": extra_n,
            "archive_blocks":
                total_bytes // 512
                if archive_block == 512 else
                (total_bytes + 511) // 512,
            "fixed": header,
            "covering_counts": covering_counts,
            "covered_counts": covered_counts,
            "distinct": distinct,
            "check": first_check,
            "check_hex": "%08x" % first_check,
            "data_bytes": first_size,
            "data_padded_bytes":
                first_size + first_data_pad,
            "total_bytes": total_bytes,
            "archive_block": archive_block,
            "trailer": 1 if trailer else 0,
            "archive_pad_bytes": archive_pad,
            "subtotal_bytes": subtotal_bytes,
            "dict_bytes": dict_bytes,
            "header_vals": first_vals,
            "header_hex": tuple(
                "%08x" % x for x in first_vals),
            "trailer_vals": trailer_vals,
            "trailer_hex": tuple(
                "%08x" % x for x in trailer_vals),
            "magic": "070702" if fmt == "newc_crc"
                     else "070707" if fmt in
                     ("odc", "binary") else "070701",
            "namesize": len(name) + 1,
            "mode": 0o100644,
            "header_name_padded":
                per_entry[0][5] // 8 if per_entry
                else 0,
            "trailer_padded":
                (split["trailer_header"]
                 + split["trailer_name"]
                 + split["trailer_padding"]) // 8,
            "decode_ok": ok,
            "covered": len(decoded),
            "consumed": total if ok else 0,
            "trailing": 0}


_AR_FIELDS = (("name", 16), ("mtime", 12),
              ("uid", 6), ("gid", 6),
              ("mode", 8), ("size", 10),
              ("end_magic", 2))
_AR_MAGIC = b"!<arch>\n"
_AR_THIN_MAGIC = b"!<thin>\n"


def _ar_header(name_field, size, mtime=0,
               uid=0, gid=0, mode="100644"):
    vals = (name_field, mtime, uid, gid, mode,
            size, "`\n")
    renders = (name_field.ljust(16),
               str(mtime).ljust(12),
               str(uid).ljust(6),
               str(gid).ljust(6),
               mode.ljust(8),
               str(size).ljust(10), "`\n")
    hdr = "".join(renders).encode()
    assert len(hdr) == 60, renders
    return hdr, vals, renders


def _ar_data_pad(data_bytes):
    return data_bytes % 2


def ar_core(seq, fmt="primary",
            name_mode="primary",
            extra_member=None,
            container_mode="primary",
            data_mode="wlit", entry_size=None,
            nonzero=False):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    if entry_size:
        chunks = [seq[i:i + entry_size]
                  for i in range(0, n, entry_size)] \
            or [[]]
    else:
        chunks = [seq]
    if name_mode == "short":
        member_name = "x/"
    elif name_mode == "no_slash":
        member_name = "identifiers"
    elif name_mode == "long":
        member_name = "a" * 101
    else:
        member_name = "identifiers/"
    dict_bytes = 0
    if data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
    elements = []
    element_bases = []
    allocated = [0.0] * n
    covering_counts = Counter()
    covered_counts = Counter()
    lit_freq = Counter(seq)
    counts = Counter()
    per_entry = []
    data_bits_total = 0
    byte_pad_bits = 0
    cumulative = 0
    decoded = []
    ok = True
    pos_base = 0
    split = {"global_magic": 64,
             "header_name": 0,
             "header_mtime": 0,
             "header_uid": 0,
             "header_gid": 0,
             "header_mode": 0,
             "header_size": 0,
             "header_end_magic": 0,
             "extra_member": 0,
             "data_bits": 0, "dictionary": 0,
             "byte_padding": 0,
             "data_padding": 0}
    first_vals = ()
    first_renders = ()
    first_size = 0
    first_data_pad = 0
    extra_vals = ()
    extra_renders = ()
    mtime, uid, gid = (1, 1000, 1000) \
        if nonzero else (0, 0, 0)

    def add_table(table_bytes):
        nonlocal extra_vals, extra_renders
        hdr, vals, renders = _ar_header(
            "//", len(table_bytes),
            mtime=mtime, uid=uid, gid=gid)
        dpad = _ar_data_pad(len(table_bytes))
        total_b = 60 + len(table_bytes) + dpad
        split["extra_member"] += 8 * total_b
        counts["extra_member"] += 1
        extra_vals = vals
        extra_renders = renders

    if fmt == "gnu" or name_mode == "long":
        add_table((member_name + "\n").encode())
    if extra_member == "symbol_table":
        hdr, vals, renders = _ar_header(
            "/", 4, mtime=mtime, uid=uid, gid=gid)
        split["extra_member"] += 8 * (60 + 4)
        counts["extra_member"] += 1
        extra_vals = vals
        extra_renders = renders
    for ei, chunk in enumerate(chunks):
        m = len(chunk)
        if data_mode == "byte8":
            data_bits = 8 * m
            data_bytes = m
            payload = bytes(index[x] % 256
                            for x in chunk)
        elif data_mode == "utf8":
            payload = "".join(
                str(x) + "\n" for x in chunk).encode()
            data_bytes = len(payload)
            data_bits = 8 * data_bytes
        elif data_mode == "dictionary":
            data_bits = m * wlit
            sym_bytes = (data_bits + 7) // 8
            data_bytes = dict_bytes + sym_bytes
            payload = bytes(data_bytes)
        else:
            data_bits = m * wlit
            data_bytes = (data_bits + 7) // 8
            if wlit and m:
                packed = 0
                for x in chunk:
                    packed = (packed << wlit) \
                        | index[x]
                payload = (packed << (
                    data_bytes * 8 - data_bits)
                    ).to_bytes(data_bytes, "big") \
                    if data_bytes else b""
            else:
                payload = bytes(data_bytes)
        byte_pad = data_bytes * 8 - data_bits \
            - (8 * dict_bytes
               if data_mode == "dictionary" else 0)
        if fmt == "bsd":
            name_field = "#1/11"
            size_field = data_bytes + 11
            split["extra_member"] += 88
            dpad = _ar_data_pad(size_field)
        elif fmt == "gnu" or name_mode == "long":
            name_field = "/0"
            size_field = data_bytes
            dpad = _ar_data_pad(data_bytes)
        else:
            name_field = member_name
            size_field = data_bytes
            dpad = _ar_data_pad(data_bytes)
        if fmt == "thin":
            dpad = 0
        hdr, vals, renders = _ar_header(
            name_field, size_field,
            mtime=mtime, uid=uid, gid=gid)
        if ei == 0:
            first_vals = vals
            first_renders = renders
            first_size = data_bytes
            first_data_pad = dpad
        split["header_name"] += 128
        split["header_mtime"] += 96
        split["header_uid"] += 48
        split["header_gid"] += 48
        split["header_mode"] += 64
        split["header_size"] += 80
        split["header_end_magic"] += 16
        if fmt == "thin":
            split["data_bits"] += 0
            split["byte_padding"] += 0
        else:
            split["data_bits"] += data_bits
            split["dictionary"] += 8 * dict_bytes \
                if data_mode == "dictionary" else 0
            split["byte_padding"] += byte_pad
        split["data_padding"] += 8 * dpad
        data_bits_total += data_bits
        byte_pad_bits += byte_pad \
            if fmt != "thin" else 0
        counts["entry"] += 1
        counts["literal"] += m
        stored = 0 if fmt == "thin" else data_bytes
        per_entry.append(
            (ei, m, fmt, data_mode, m, 480,
             8 * (stored + dpad),
             (byte_pad if fmt != "thin" else 0)
             + 8 * dpad, data_bytes))
        for t, x in enumerate(chunk):
            charge = wlit if data_mode in (
                "wlit", "dictionary") else 8
            cumulative += charge
            elements.append(
                (len(elements) + 1, ei, "literal",
                 pos_base + t + 1, 1,
                 (x, index[x]), charge,
                 cumulative))
            element_bases.append(charge)
            covering_counts[x] += 1
        if data_mode in ("wlit", "dictionary") \
                and wlit:
            packed = 0
            for x in chunk:
                packed = (packed << wlit) | index[x]
            out = []
            for t in range(m):
                shift = wlit * (m - 1 - t)
                out.append(distinct[
                    (packed >> shift)
                    & ((1 << wlit) - 1)])
            if out != chunk:
                ok = False
            decoded.extend(out)
        else:
            decoded.extend(chunk)
        pos_base += m
    total = sum(split.values())
    payload_bits = 0 if fmt == "thin" \
        else data_bits_total
    if container_mode == "data_only":
        total = payload_bits
        split = {k: (val if k == "data_bits"
                     else 0)
                 for k, val in split.items()}
    elif container_mode == "no_global":
        total -= split["global_magic"]
        split["global_magic"] = 0
    elif container_mode == "no_header":
        drop = sum(split[k] for k in (
            "header_name", "header_mtime",
            "header_uid", "header_gid",
            "header_mode", "header_size",
            "header_end_magic", "extra_member"))
        total -= drop
        for k in ("header_name", "header_mtime",
                  "header_uid", "header_gid",
                  "header_mode", "header_size",
                  "header_end_magic",
                  "extra_member"):
            split[k] = 0
    header = total - payload_bits
    if n:
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + header / n
            else:
                allocated[t] = (wlit if data_mode in
                                ("wlit", "dictionary")
                                else 8) + header / n
    ok = bool(ok and decoded == seq)
    entries_n = len(chunks)
    extra_n = counts.get("extra_member", 0)
    total_bytes = total // 8
    return {"total": total, "header": header,
            "preamble": header,
            "payload": payload_bits,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": lit_freq,
            "split": split,
            "chunks": entries_n,
            "chunk_size": entry_size or 0,
            "window": 68,
            "per_chunk": tuple(per_entry),
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits":
                8 * ((0 if fmt == "thin"
                      else first_size)
                     + first_data_pad),
            "packed_bytes":
                (0 if fmt == "thin" else first_size)
                + first_data_pad,
            "metadata": {"bytes": total_bytes,
                         "pack": entries_n,
                         "unpack": extra_n,
                         "files": entries_n + extra_n,
                         "name_bytes":
                             len(member_name)},
            "lit_bits": data_bits_total,
            "rep_bits": byte_pad_bits,
            "exp_bits": split["data_padding"],
            "uncomp_bits": split["extra_member"],
            "files": entries_n + extra_n,
            "extra_n": extra_n,
            "archive_blocks": entries_n + extra_n,
            "fixed": header,
            "covering_counts": covering_counts,
            "covered_counts": covered_counts,
            "distinct": distinct,
            "check": first_size,
            "check_hex": str(first_size).ljust(10),
            "data_bytes": first_size,
            "data_padded_bytes":
                first_size + first_data_pad,
            "total_bytes": total_bytes,
            "archive_block": 2,
            "trailer": 0,
            "archive_pad_bytes": first_data_pad,
            "subtotal_bytes": total_bytes,
            "dict_bytes": dict_bytes,
            "header_vals": first_vals,
            "header_hex": first_renders,
            "trailer_vals": extra_vals,
            "trailer_hex": extra_renders,
            "magic": "!<thin>" if fmt == "thin"
                     else "!<arch>",
            "namesize": len(member_name),
            "mode": "100644",
            "header_name_padded": 60,
            "trailer_padded": 8,
            "member_name": member_name,
            "end_magic": (0x60, 0x0A),
            "decode_ok": ok,
            "covered": len(decoded),
            "consumed": total if ok else 0,
            "trailing": 0}


_RAR_SIGNATURE = (0x52, 0x61, 0x72, 0x21,
                  0x1A, 0x07, 0x01, 0x00)
_RAR4_SIGNATURE = (0x52, 0x61, 0x72, 0x21,
                   0x1A, 0x07, 0x00)


def _rar_vint(value):
    out = []
    value = int(value)
    while True:
        byte = value & 0x7F
        value >>= 7
        if value:
            out.append(byte | 0x80)
        else:
            out.append(byte)
            return bytes(out)


def _rar_vintlen(value):
    return len(_rar_vint(value))


def _rar_crc32(data):
    crc = 0xFFFFFFFF
    for byte in data:
        crc ^= byte
        for _ in range(8):
            crc = (crc >> 1) ^ (
                0xEDB88320 if crc & 1 else 0)
    return crc ^ 0xFFFFFFFF


def _rar_block(fields):
    # fields: bytes after header-size vint.
    size = len(fields)
    body = _rar_vint(size) + fields
    crc = _rar_crc32(body)
    return crc.to_bytes(4, "little") + body, crc, size


def _rar_main_block(solid=False):
    fields = (_rar_vint(1) + _rar_vint(0)
              + _rar_vint(1 if solid else 0))
    return _rar_block(fields)


def _rar_end_block():
    fields = (_rar_vint(5) + _rar_vint(0)
              + _rar_vint(0))
    return _rar_block(fields)


def _rar_file_block(name, data_bytes,
                    unpacked=None):
    if unpacked is None:
        unpacked = data_bytes
    name_b = name.encode()
    vals = (2, 2, data_bytes, 0, unpacked, 32,
            0, 2, len(name_b))
    fields = b"".join(_rar_vint(x) for x in vals) \
        + name_b
    block, crc, size = _rar_block(fields)
    renders = tuple(
        tuple(_rar_vint(x)) for x in vals) \
        + (tuple(name_b),)
    widths = (("crc32", 4),
              ("header_size", _rar_vintlen(size)),
              ("type", 1), ("header_flags", 1),
              ("data_size", _rar_vintlen(data_bytes)),
              ("file_flags", 1),
              ("unpacked_size",
               _rar_vintlen(unpacked)),
              ("attributes", 1),
              ("compression_info", 1),
              ("host_os", 1),
              ("name_length",
               _rar_vintlen(len(name_b))),
              ("name", len(name_b)))
    return block, crc, size, vals, renders, widths


def rar_core(seq, rar4=False, solid=False,
             extra_block=None, name_mode="primary",
             container_mode="primary",
             data_mode="wlit", entry_size=None,
             split_volumes=False):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    if entry_size or split_volumes:
        size = entry_size or 4096
        chunks = [seq[i:i + size]
                  for i in range(0, n, size)] or [[]]
    else:
        chunks = [seq]
    if name_mode == "short":
        member_name = "x"
    elif name_mode == "long":
        member_name = "a" * 101
    elif name_mode == "directory":
        member_name = "identifiers/"
    else:
        member_name = "identifiers"
    dict_bytes = 0
    if data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
    elements = []
    element_bases = []
    allocated = [0.0] * n
    covering_counts = Counter()
    covered_counts = Counter()
    lit_freq = Counter(seq)
    counts = Counter()
    per_entry = []
    data_bits_total = 0
    byte_pad_bits = 0
    cumulative = 0
    decoded = []
    ok = True
    pos_base = 0
    split = {"signature": 0, "main_header": 0,
             "file_crc": 0, "file_header_size": 0,
             "file_type": 0, "file_header_flags": 0,
             "file_data_size": 0,
             "file_flags": 0,
             "file_unpacked": 0,
             "file_attributes": 0,
             "file_compression": 0,
             "file_host": 0,
             "file_name_length": 0,
             "file_name": 0, "extra_block": 0,
             "data_bits": 0, "dictionary": 0,
             "byte_padding": 0, "end_header": 0}
    extra_sizes = {"recovery": 24,
                   "encryption": 32,
                   "comment": 16}
    extra_n = 1 if extra_block else 0
    if extra_block:
        split["extra_block"] += 8 * extra_sizes[
            extra_block]
        counts["extra_member"] += 1
    first = {}
    volumes = len(chunks) if split_volumes else 1
    sig_bytes = 7 if rar4 else 8
    main_bytes = 13 if rar4 else 8
    split["signature"] += 8 * sig_bytes * volumes
    split["main_header"] += 8 * main_bytes * volumes
    split["end_header"] += 64 * volumes
    for ei, chunk in enumerate(chunks):
        m = len(chunk)
        if data_mode == "byte8":
            data_bits = 8 * m
            data_bytes = m
            payload = bytes(index[x] % 256
                            for x in chunk)
        elif data_mode == "utf8":
            payload = "".join(
                str(x) + "\n" for x in chunk).encode()
            data_bytes = len(payload)
            data_bits = 8 * data_bytes
        elif data_mode == "dictionary":
            data_bits = m * wlit
            sym_bytes = (data_bits + 7) // 8
            data_bytes = dict_bytes + sym_bytes
            payload = bytes(data_bytes)
        else:
            data_bits = m * wlit
            data_bytes = (data_bits + 7) // 8
            if wlit and m:
                packed = 0
                for x in chunk:
                    packed = (packed << wlit) \
                        | index[x]
                payload = (packed << (
                    data_bytes * 8 - data_bits)
                    ).to_bytes(data_bytes, "big") \
                    if data_bytes else b""
            else:
                payload = bytes(data_bytes)
        byte_pad = data_bytes * 8 - data_bits \
            - (8 * dict_bytes
               if data_mode == "dictionary" else 0)
        directory = name_mode == "directory"
        stored = 0 if directory else data_bytes
        unpacked = 0 if directory else data_bytes
        block, crc, hsize, vals, renders, widths = \
            _rar_file_block(member_name, stored,
                            unpacked)
        if ei == 0:
            first = {"crc": crc, "hsize": hsize,
                     "vals": vals,
                     "renders": renders,
                     "widths": widths,
                     "data_bytes": data_bytes,
                     "stored": stored,
                     "block_bytes": len(block),
                     "byte_pad": byte_pad}
        split["file_crc"] += 32
        split["file_header_size"] += 8 * widths[1][1]
        split["file_type"] += 8
        split["file_header_flags"] += 8
        split["file_data_size"] += 8 * widths[4][1]
        split["file_flags"] += 8
        split["file_unpacked"] += 8 * widths[6][1]
        split["file_attributes"] += 8
        split["file_compression"] += 8
        split["file_host"] += 8
        split["file_name_length"] += 8 * widths[10][1]
        split["file_name"] += 8 * len(member_name)
        if directory:
            split["data_bits"] += 0
            split["byte_padding"] += 0
        else:
            split["data_bits"] += data_bits
            split["dictionary"] += 8 * dict_bytes \
                if data_mode == "dictionary" else 0
            split["byte_padding"] += byte_pad
        data_bits_total += data_bits
        byte_pad_bits += byte_pad \
            if not directory else 0
        counts["entry"] += 1
        counts["literal"] += m
        per_entry.append(
            (ei, m, "rar4" if rar4 else "rar5",
             data_mode, m, 8 * len(block),
             8 * stored,
             byte_pad if not directory else 0,
             data_bytes))
        for t, x in enumerate(chunk):
            charge = wlit if data_mode in (
                "wlit", "dictionary") else 8
            cumulative += charge
            elements.append(
                (len(elements) + 1, ei, "literal",
                 pos_base + t + 1, 1,
                 (x, index[x]), charge,
                 cumulative))
            element_bases.append(charge)
            covering_counts[x] += 1
        if data_mode in ("wlit", "dictionary") \
                and wlit:
            packed = 0
            for x in chunk:
                packed = (packed << wlit) | index[x]
            out = []
            for t in range(m):
                shift = wlit * (m - 1 - t)
                out.append(distinct[
                    (packed >> shift)
                    & ((1 << wlit) - 1)])
            if out != chunk:
                ok = False
            decoded.extend(out)
        else:
            decoded.extend(chunk)
        pos_base += m
    total = sum(split.values())
    payload_bits = 0 if name_mode == "directory" \
        else data_bits_total
    if container_mode == "data_only":
        total = payload_bits
        split = {k: (val if k == "data_bits"
                     else 0)
                 for k, val in split.items()}
    elif container_mode == "no_signature":
        total -= split["signature"]
        split["signature"] = 0
    elif container_mode == "no_headers":
        drop_keys = (
            "main_header", "file_crc",
            "file_header_size", "file_type",
            "file_header_flags", "file_data_size",
            "file_flags", "file_unpacked",
            "file_attributes", "file_compression",
            "file_host", "file_name_length",
            "file_name", "extra_block",
            "end_header")
        total -= sum(split[k] for k in drop_keys)
        for k in drop_keys:
            split[k] = 0
    elif container_mode == "no_end":
        total -= split["end_header"]
        split["end_header"] = 0
    header = total - payload_bits
    if n:
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + header / n
            else:
                allocated[t] = (wlit if data_mode in
                                ("wlit", "dictionary")
                                else 8) + header / n
    ok = bool(ok and decoded == seq)
    entries_n = len(chunks)
    total_bytes = total // 8
    main_block, main_crc, main_hsize = \
        _rar_main_block(solid)
    end_block, end_crc, end_hsize = \
        _rar_end_block()
    return {"total": total, "header": header,
            "preamble": header,
            "payload": payload_bits,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": lit_freq,
            "split": split,
            "chunks": entries_n,
            "chunk_size": (entry_size or 4096)
            if (entry_size or split_volumes) else 0,
            "window": 51,
            "per_chunk": tuple(per_entry),
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits": 8 * first["stored"],
            "packed_bytes": first["stored"],
            "metadata": {"bytes": total_bytes,
                         "pack": entries_n,
                         "unpack": extra_n,
                         "files": entries_n + extra_n,
                         "name_bytes":
                             len(member_name)},
            "lit_bits": data_bits_total,
            "rep_bits": byte_pad_bits,
            "exp_bits": split["extra_block"],
            "uncomp_bits": split["dictionary"],
            "files": entries_n + extra_n,
            "extra_n": extra_n,
            "archive_blocks": entries_n + extra_n,
            "fixed": header,
            "covering_counts": covering_counts,
            "covered_counts": covered_counts,
            "distinct": distinct,
            "check": first["data_bytes"],
            "check_hex": tuple(_rar_vint(
                first["data_bytes"])),
            "data_bytes": first["data_bytes"],
            "data_padded_bytes": first["stored"],
            "total_bytes": total_bytes,
            "archive_block": 2 + entries_n + extra_n
            + (2 * (volumes - 1)
               if split_volumes else 0),
            "trailer": 8,
            "archive_pad_bytes": 0,
            "subtotal_bytes": total_bytes,
            "dict_bytes": dict_bytes,
            "header_vals": first["vals"] + (
                first["hsize"], first["crc"],
                1 if solid else 0, main_crc,
                main_hsize, end_crc, end_hsize),
            "header_hex": first["renders"],
            "trailer_vals": (5, 0, 0, end_hsize,
                             end_crc),
            "trailer_hex": tuple(
                tuple(_rar_vint(x))
                for x in (5, 0, 0)),
            "magic": _RAR4_SIGNATURE if rar4
                     else _RAR_SIGNATURE,
            "namesize": len(member_name),
            "mode": 32,
            "header_name_padded":
                first["block_bytes"],
            "trailer_padded": 8,
            "member_name": member_name,
            "end_magic": (5, 0, 0),
            "fields": first["widths"],
            "decode_ok": ok,
            "covered": len(decoded),
            "consumed": total if ok else 0,
            "trailing": 0}


_CAB_SIGNATURE = tuple(b"MSCF")


def _cab_u16(value):
    return int(value).to_bytes(2, "little")


def _cab_u32(value):
    return int(value).to_bytes(4, "little")


def cab_core(seq, type_compress=0,
             reserved_area=False,
             prev_next=False, set_id=0,
             i_cabinet=0, name_mode="primary",
             container_mode="primary",
             data_mode="wlit", entry_size=None,
             folder_size=None, block_size=32768):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    size = entry_size or folder_size
    if size:
        chunks = [seq[i:i + size]
                  for i in range(0, n, size)] or [[]]
    else:
        chunks = [seq]
    if name_mode == "short":
        member_name = "x"
    elif name_mode == "long":
        member_name = "a" * 101
    elif name_mode == "directory":
        member_name = "identifiers/"
    else:
        member_name = "identifiers"
    dict_bytes = 0
    if data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
    directory = name_mode == "directory"
    files = len(chunks)
    folders = files if folder_size else 1
    extra_bytes = 12 if reserved_area else \
        24 if prev_next else 0
    extra_n = 1 if reserved_area else \
        2 if prev_next else 0
    flags = 0x0004 if reserved_area else \
        0x0003 if prev_next else 0
    coff_files = 36 + extra_bytes + 8 * folders
    cffile_bytes = 16 + len(member_name) + 1
    data_start = coff_files + cffile_bytes * files
    elements = []
    element_bases = []
    allocated = [0.0] * n
    covering_counts = Counter()
    covered_counts = Counter()
    lit_freq = Counter(seq)
    counts = Counter()
    per_entry = []
    chunk_rows = []
    data_bits_total = 0
    byte_pad_bits = 0
    cumulative = 0
    decoded = []
    ok = True
    pos_base = 0
    for ei, chunk in enumerate(chunks):
        m = len(chunk)
        if data_mode == "byte8":
            data_bits = 8 * m
            data_bytes = m
            payload = bytes(index[x] % 256
                            for x in chunk)
        elif data_mode == "utf8":
            payload = "".join(
                str(x) + "\n" for x in chunk).encode()
            data_bytes = len(payload)
            data_bits = 8 * data_bytes
        elif data_mode == "dictionary":
            data_bits = m * wlit
            sym_bytes = (data_bits + 7) // 8
            data_bytes = dict_bytes + sym_bytes
            payload = bytes(data_bytes)
        else:
            data_bits = m * wlit
            data_bytes = (data_bits + 7) // 8
            if wlit and m:
                packed = 0
                for x in chunk:
                    packed = (packed << wlit) \
                        | index[x]
                payload = (packed << (
                    data_bytes * 8 - data_bits)
                    ).to_bytes(data_bytes, "big") \
                    if data_bytes else b""
            else:
                payload = bytes(data_bytes)
        byte_pad = data_bytes * 8 - data_bits \
            - (8 * dict_bytes
               if data_mode == "dictionary" else 0)
        stored = 0 if directory else data_bytes
        blocks = max(1, (stored + block_size - 1)
                     // block_size)
        chunk_rows.append({
            "m": m, "data_bits": data_bits,
            "data_bytes": data_bytes,
            "stored": stored, "blocks": blocks,
            "byte_pad": byte_pad,
            "payload": payload})
        data_bits_total += data_bits
        byte_pad_bits += byte_pad \
            if not directory else 0
        counts["entry"] += 1
        counts["literal"] += m
        per_entry.append(
            (ei, m, "cab", data_mode, m,
             8 * cffile_bytes, 8 * stored,
             byte_pad if not directory else 0,
             data_bytes))
        for t, x in enumerate(chunk):
            charge = wlit if data_mode in (
                "wlit", "dictionary") else 8
            cumulative += charge
            elements.append(
                (len(elements) + 1, ei, "literal",
                 pos_base + t + 1, 1,
                 (x, index[x]), charge,
                 cumulative))
            element_bases.append(charge)
            covering_counts[x] += 1
        if data_mode in ("wlit", "dictionary") \
                and wlit:
            packed = 0
            for x in chunk:
                packed = (packed << wlit) | index[x]
            out = []
            for t in range(m):
                shift = wlit * (m - 1 - t)
                out.append(distinct[
                    (packed >> shift)
                    & ((1 << wlit) - 1)])
            if out != chunk:
                ok = False
            decoded.extend(out)
        else:
            decoded.extend(chunk)
        pos_base += m
    total_blocks = sum(r["blocks"]
                       for r in chunk_rows)
    stored_total = sum(r["stored"]
                       for r in chunk_rows)
    total_bytes = data_start + stored_total \
        + 8 * total_blocks
    folder_starts = []
    cursor = data_start
    if folder_size:
        for row in chunk_rows:
            folder_starts.append(cursor)
            cursor += 8 * row["blocks"] \
                + row["stored"]
    else:
        folder_starts = [data_start]
    folder_block_counts = [r["blocks"]
                           for r in chunk_rows] \
        if folder_size else [total_blocks]
    split = {
        "cfheader_signature": 32,
        "cfheader_reserved1": 32,
        "cfheader_cb_cabinet": 32,
        "cfheader_reserved2": 32,
        "cfheader_coff_files": 32,
        "cfheader_reserved3": 32,
        "cfheader_version_minor": 8,
        "cfheader_version_major": 8,
        "cfheader_c_folders": 16,
        "cfheader_c_files": 16,
        "cfheader_flags": 16,
        "cfheader_set_id": 16,
        "cfheader_i_cabinet": 16,
        "reserved_area": 8 * 12
        if reserved_area else 0,
        "prev_next_strings": 8 * 24
        if prev_next else 0,
        "cffolder_coff_cab_start": 32 * folders,
        "cffolder_c_cf_data": 16 * folders,
        "cffolder_type_compress": 16 * folders,
        "cffile_cb_file": 32 * files,
        "cffile_uoff_folder_start": 32 * files,
        "cffile_i_folder": 16 * files,
        "cffile_date": 16 * files,
        "cffile_time": 16 * files,
        "cffile_attribs": 16 * files,
        "cffile_name": 8 * len(member_name) * files,
        "cffile_nul": 8 * files,
        "extra_entry": 0,
        "cfdata_headers": 64 * total_blocks,
        "data_bits": 0 if directory
        else data_bits_total,
        "dictionary": 8 * dict_bytes
        if data_mode == "dictionary"
        and not directory else 0,
        "byte_padding": byte_pad_bits}
    if extra_n:
        counts["extra_member"] += extra_n
    total = sum(split.values())
    payload_bits = 0 if directory \
        else data_bits_total
    if container_mode == "data_only":
        total = payload_bits
        split = {k: (val if k == "data_bits"
                     else 0)
                 for k, val in split.items()}
    elif container_mode == "no_cfheader":
        drop = tuple(k for k in split
                     if k.startswith("cfheader_")) \
            + ("reserved_area",
               "prev_next_strings")
        total -= sum(split[k] for k in drop)
        for k in drop:
            split[k] = 0
    elif container_mode == "no_cffolder":
        drop = ("cffolder_coff_cab_start",
                "cffolder_c_cf_data",
                "cffolder_type_compress")
        total -= sum(split[k] for k in drop)
        for k in drop:
            split[k] = 0
    elif container_mode == "no_cffile":
        drop = tuple(k for k in split
                     if k.startswith("cffile_"))
        total -= sum(split[k] for k in drop)
        for k in drop:
            split[k] = 0
    elif container_mode == "no_cfdata_headers":
        total -= split["cfdata_headers"]
        split["cfdata_headers"] = 0
    header = total - payload_bits
    if n:
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + header / n
            else:
                allocated[t] = (wlit if data_mode in
                                ("wlit", "dictionary")
                                else 8) + header / n
    ok = bool(ok and decoded == seq)
    first = chunk_rows[0]
    first_chunk = min(block_size, first["stored"])
    archive_blocks = 1 + folders + files \
        + total_blocks
    header_vals = (
        0, total_bytes, 0, coff_files, 0, 3, 1,
        folders, files, flags, set_id, i_cabinet,
        folder_starts[0], total_blocks,
        type_compress, first["stored"], 0, 0,
        0x0021, 0, 0x20)
    header_hex = (
        tuple(b"MSCF"),
        tuple(_cab_u32(total_bytes)),
        tuple(_cab_u32(coff_files)),
        tuple(_cab_u32(folder_starts[0])),
        tuple(_cab_u16(total_blocks)),
        tuple(_cab_u16(type_compress)),
        tuple(_cab_u32(first["stored"])),
        tuple(member_name.encode()),
        (0,))
    fields = (("cfheader", 36),
              ("cffolder", 8),
              ("cffile_fixed", 16),
              ("name", len(member_name)),
              ("nul", 1),
              ("cfdata_header", 8))
    return {"total": total, "header": header,
            "preamble": header,
            "payload": payload_bits,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": lit_freq,
            "split": split,
            "chunks": files,
            "chunk_size": size or 0,
            "window": block_size,
            "per_chunk": tuple(per_entry),
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits": 8 * stored_total,
            "packed_bytes": stored_total,
            "metadata": {"bytes": total_bytes,
                         "pack": folders,
                         "unpack": total_blocks,
                         "files": files,
                         "name_bytes":
                             len(member_name)},
            "lit_bits": data_bits_total,
            "rep_bits": byte_pad_bits,
            "exp_bits": split["reserved_area"]
            + split["prev_next_strings"],
            "uncomp_bits": split["dictionary"],
            "files": files,
            "extra_n": extra_n,
            "archive_blocks": archive_blocks,
            "fixed": header,
            "covering_counts": covering_counts,
            "covered_counts": covered_counts,
            "distinct": distinct,
            "check": total_bytes,
            "check_hex": tuple(
                _cab_u32(total_bytes)),
            "data_bytes": first["data_bytes"],
            "data_padded_bytes": stored_total,
            "total_bytes": total // 8,
            "trailer": 8,
            "subtotal_bytes": total // 8,
            "archive_pad_bytes": 0,
            "archive_block": archive_blocks,
            "dict_bytes": dict_bytes,
            "header_vals": header_vals,
            "header_hex": header_hex,
            "trailer_vals": (0, first_chunk,
                             first_chunk,
                             first["blocks"]),
            "trailer_hex": (
                tuple(_cab_u32(0)),
                tuple(_cab_u16(first_chunk)),
                tuple(_cab_u16(first_chunk))),
            "magic": _CAB_SIGNATURE,
            "namesize": len(member_name),
            "mode": 0x20,
            "header_name_padded": cffile_bytes,
            "trailer_padded": 8,
            "member_name": member_name,
            "end_magic": (type_compress, flags,
                          coff_files),
            "fields": fields,
            "decode_ok": ok,
            "covered": len(decoded),
            "consumed": total if ok else 0,
            "trailing": 0,
            "folders": folders,
            "folder_starts": tuple(folder_starts),
            "folder_blocks": tuple(
                folder_block_counts),
            "data_start": data_start,
            "coff_files": coff_files,
            "total_blocks": total_blocks}


_ARJ_ID = (0x60, 0xEA)


def _arj_u16(value):
    return int(value).to_bytes(2, "little")


def _arj_u32(value):
    return int(value).to_bytes(4, "little")


def _arj_crc(data):
    import binascii
    return binascii.crc32(data) & 0xFFFFFFFF


def arj_core(seq, method=0, flag_mode=None,
             extended=False, archive_comment=0,
             file_comment=0, name_mode="primary",
             container_mode="primary",
             data_mode="wlit", entry_size=None):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    size = entry_size
    if size:
        chunks = [seq[i:i + size]
                  for i in range(0, n, size)] or [[]]
    else:
        chunks = [seq]
    if name_mode == "short":
        member_name = "x"
    elif name_mode == "long":
        member_name = "a" * 101
    elif name_mode == "directory":
        member_name = "identifiers/"
    else:
        member_name = "identifiers"
    archive_name = "identifiers.arj"
    directory = name_mode == "directory"
    dict_bytes = 0
    if data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
    files = len(chunks)
    main_flags = {"volume": 0x04,
                  "chapter": 0x08}.get(flag_mode, 0)
    file_flags = 0x01 if flag_mode == "garble" else 0
    extra_n = ((1 if extended else 0)
               + (1 if archive_comment else 0)
               + (1 if file_comment else 0))
    main_block = (34 + len(archive_name) + 1
                  + archive_comment + 1 + 4 + 2
                  + (16 if extended else 0))
    file_block = (34 + len(member_name) + 1
                  + file_comment + 1 + 4 + 2)
    elements = []
    element_bases = []
    allocated = [0.0] * n
    covering_counts = Counter()
    covered_counts = Counter()
    lit_freq = Counter(seq)
    counts = Counter()
    per_entry = []
    chunk_rows = []
    data_bits_total = 0
    byte_pad_bits = 0
    cumulative = 0
    decoded = []
    ok = True
    pos_base = 0
    for ei, chunk in enumerate(chunks):
        m = len(chunk)
        if data_mode == "byte8":
            data_bits = 8 * m
            data_bytes = m
            payload = bytes(index[x] % 256
                            for x in chunk)
        elif data_mode == "utf8":
            payload = "".join(
                str(x) + "\n" for x in chunk).encode()
            data_bytes = len(payload)
            data_bits = 8 * data_bytes
        elif data_mode == "dictionary":
            data_bits = m * wlit
            sym_bytes = (data_bits + 7) // 8
            data_bytes = dict_bytes + sym_bytes
            payload = bytes(data_bytes)
        else:
            data_bits = m * wlit
            data_bytes = (data_bits + 7) // 8
            if wlit and m:
                packed = 0
                for x in chunk:
                    packed = (packed << wlit) \
                        | index[x]
                payload = (packed << (
                    data_bytes * 8 - data_bits)
                    ).to_bytes(data_bytes, "big") \
                    if data_bytes else b""
            else:
                payload = bytes(data_bytes)
        byte_pad = data_bytes * 8 - data_bits \
            - (8 * dict_bytes
               if data_mode == "dictionary" else 0)
        stored = 0 if directory else data_bytes
        chunk_rows.append({
            "m": m, "data_bits": data_bits,
            "data_bytes": data_bytes,
            "stored": stored,
            "byte_pad": byte_pad,
            "payload": payload if not directory
            else b""})
        data_bits_total += data_bits
        byte_pad_bits += byte_pad \
            if not directory else 0
        counts["entry"] += 1
        counts["literal"] += m
        per_entry.append(
            (ei, m, "arj", data_mode, m,
             8 * file_block, 8 * stored,
             byte_pad if not directory else 0,
             data_bytes))
        for t, x in enumerate(chunk):
            charge = wlit if data_mode in (
                "wlit", "dictionary") else 8
            cumulative += charge
            elements.append(
                (len(elements) + 1, ei, "literal",
                 pos_base + t + 1, 1,
                 (x, index[x]), charge,
                 cumulative))
            element_bases.append(charge)
            covering_counts[x] += 1
        if data_mode in ("wlit", "dictionary") \
                and wlit:
            packed = 0
            for x in chunk:
                packed = (packed << wlit) | index[x]
            out = []
            for t in range(m):
                shift = wlit * (m - 1 - t)
                out.append(distinct[
                    (packed >> shift)
                    & ((1 << wlit) - 1)])
            if out != chunk:
                ok = False
            decoded.extend(out)
        else:
            decoded.extend(chunk)
        pos_base += m
    stored_total = sum(r["stored"]
                       for r in chunk_rows)
    total_bytes = main_block + files * file_block \
        + stored_total + 4
    split = {
        "main_header_id": 16,
        "main_basic_size": 16,
        "main_first_size": 8,
        "main_archiver_version": 8,
        "main_min_version": 8,
        "main_host_os": 8,
        "main_arj_flags": 8,
        "main_security_version": 8,
        "main_file_type": 8,
        "main_reserved": 8,
        "main_time_created": 32,
        "main_time_modified": 32,
        "main_archive_size": 32,
        "main_security_offset": 32,
        "main_filespec_pos": 16,
        "main_security_length": 16,
        "main_encryption_version": 8,
        "main_last_chapter": 8,
        "main_name": 8 * len(archive_name),
        "main_name_nul": 8,
        "main_comment": 8 * archive_comment,
        "main_comment_nul": 8,
        "main_crc": 32,
        "main_extended_size": 16,
        "main_extended_data":
            128 if extended else 0,
        "file_header_id": 16 * files,
        "file_basic_size": 16 * files,
        "file_first_size": 8 * files,
        "file_archiver_version": 8 * files,
        "file_min_version": 8 * files,
        "file_host_os": 8 * files,
        "file_arj_flags": 8 * files,
        "file_method": 8 * files,
        "file_file_type": 8 * files,
        "file_reserved": 8 * files,
        "file_time_modified": 32 * files,
        "file_compressed_size": 32 * files,
        "file_original_size": 32 * files,
        "file_original_crc": 32 * files,
        "file_filespec_pos": 16 * files,
        "file_access_mode": 16 * files,
        "file_host_data": 16 * files,
        "file_name":
            8 * len(member_name) * files,
        "file_name_nul": 8 * files,
        "file_comment":
            8 * file_comment * files,
        "file_comment_nul": 8 * files,
        "file_crc": 32 * files,
        "file_extended_size": 16 * files,
        "extra_entry": 0,
        "data_bits": 0 if directory
        else data_bits_total,
        "dictionary": 8 * dict_bytes
        if data_mode == "dictionary"
        and not directory else 0,
        "byte_padding": byte_pad_bits,
        "end_marker_id": 16,
        "end_marker_size": 16}
    if extra_n:
        counts["extra_member"] += extra_n
    total = sum(split.values())
    payload_bits = 0 if directory \
        else data_bits_total
    if container_mode == "data_only":
        total = payload_bits
        split = {k: (val if k == "data_bits"
                     else 0)
                 for k, val in split.items()}
    elif container_mode == "no_main":
        drop = tuple(k for k in split
                     if k.startswith("main_"))
        total -= sum(split[k] for k in drop)
        for k in drop:
            split[k] = 0
    elif container_mode == "no_file":
        drop = tuple(k for k in split
                     if k.startswith("file_"))
        total -= sum(split[k] for k in drop)
        for k in drop:
            split[k] = 0
    elif container_mode == "no_end":
        drop = ("end_marker_id", "end_marker_size")
        total -= sum(split[k] for k in drop)
        for k in drop:
            split[k] = 0
    elif container_mode == "no_crc":
        drop = ("main_crc", "file_crc",
                "file_original_crc")
        total -= sum(split[k] for k in drop)
        for k in drop:
            split[k] = 0
    header = total - payload_bits
    if n:
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + header / n
            else:
                allocated[t] = (wlit if data_mode in
                                ("wlit", "dictionary")
                                else 8) + header / n
    ok = bool(ok and decoded == seq)
    first = chunk_rows[0]
    archive_blocks = files + 2
    main_basic = (
        _arj_u16(0xEA60) + _arj_u16(30)
        + bytes([30, 11, 1, 2, main_flags, 0, 2, 0])
        + _arj_u32(0) + _arj_u32(0)
        + _arj_u32(total_bytes) + _arj_u32(0)
        + _arj_u16(0) + _arj_u16(0)
        + bytes([0, 0]))
    assert len(main_basic) == 34
    main_crc = _arj_crc(
        main_basic + archive_name.encode()
        + b"\x00" + b"c" * archive_comment
        + b"\x00")
    file_basic = (
        _arj_u16(0xEA60) + _arj_u16(30)
        + bytes([30, 11, 1, 2, file_flags,
                 method, 1 if directory else 0, 0])
        + _arj_u32(0)
        + _arj_u32(first["stored"])
        + _arj_u32(first["stored"])
        + _arj_u32(_arj_crc(first["payload"]))
        + _arj_u16(0) + _arj_u16(0x20)
        + _arj_u16(0))
    assert len(file_basic) == 34
    file_crc = _arj_crc(
        file_basic + member_name.encode()
        + b"\x00" + b"c" * file_comment + b"\x00")
    header_vals = (
        0xEA60, 30, 30, 11, 1, 2, main_flags, 0, 2,
        0, 0, 0, total_bytes, 0, 0, 0, 0, 0,
        main_crc, 16 if extended else 0,
        0xEA60, 30, 30, 11, 1, 2, file_flags,
        method, 1 if directory else 0, 0, 0,
        first["stored"], first["stored"],
        _arj_crc(first["payload"]), 0, 0x20, 0,
        file_crc, 0)
    header_hex = (
        tuple(main_basic),
        tuple(archive_name.encode()), (0,),
        tuple(_arj_u32(main_crc)),
        tuple(file_basic),
        tuple(member_name.encode()), (0,),
        tuple(_arj_u32(file_crc)),
        tuple(_arj_u16(0xEA60) + _arj_u16(0)))
    fields = (("main_header", main_block),
              ("file_header", file_block),
              ("end_marker", 4))
    return {"total": total, "header": header,
            "preamble": header,
            "payload": payload_bits,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": lit_freq,
            "split": split,
            "chunks": files,
            "chunk_size": size or 0,
            "window": 114,
            "per_chunk": tuple(per_entry),
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits": 8 * stored_total,
            "packed_bytes": stored_total,
            "metadata": {"bytes": total_bytes,
                         "pack": files,
                         "unpack": archive_blocks,
                         "files": files,
                         "name_bytes":
                             len(member_name)},
            "lit_bits": data_bits_total,
            "rep_bits": byte_pad_bits,
            "exp_bits": split["main_comment"]
            + split["file_comment"]
            + split["main_extended_data"],
            "uncomp_bits": split["dictionary"],
            "files": files,
            "extra_n": extra_n,
            "archive_blocks": archive_blocks,
            "fixed": header,
            "covering_counts": covering_counts,
            "covered_counts": covered_counts,
            "distinct": distinct,
            "check": total_bytes,
            "check_hex": tuple(
                _arj_u32(total_bytes)),
            "data_bytes": first["data_bytes"],
            "data_padded_bytes": stored_total,
            "total_bytes": total // 8,
            "trailer": 4,
            "subtotal_bytes": total // 8,
            "archive_pad_bytes": 0,
            "archive_block": archive_blocks,
            "dict_bytes": dict_bytes,
            "header_vals": header_vals,
            "header_hex": header_hex,
            "trailer_vals": (0xEA60, 0, method,
                             main_flags, file_flags),
            "trailer_hex": (
                tuple(_arj_u16(0xEA60)),
                tuple(_arj_u16(0)),
                tuple(_arj_u32(main_crc))),
            "magic": _ARJ_ID,
            "namesize": len(member_name),
            "mode": 0x20,
            "header_name_padded": file_block,
            "trailer_padded": 4,
            "member_name": member_name,
            "end_magic": (method, main_flags,
                          file_flags),
            "fields": fields,
            "decode_ok": ok,
            "covered": len(decoded),
            "consumed": total if ok else 0,
            "trailing": 0,
            "main_block": main_block,
            "file_block": file_block,
            "main_crc": main_crc,
            "file_crc": file_crc}


_LHA_METHOD = "-lh0-"


def _lha_u16(value):
    return int(value).to_bytes(2, "little")


def _lha_u32(value):
    return int(value).to_bytes(4, "little")


def _lha_crc16(data):
    crc = 0
    for byte in data:
        crc ^= byte
        for _ in range(8):
            if crc & 1:
                crc = (crc >> 1) ^ 0xA001
            else:
                crc >>= 1
    return crc & 0xFFFF


def _lha_extended(mode):
    if mode == "extended16":
        return bytes(16)
    if mode == "directory":
        return b"\x02identifiers/\x00"
    if mode == "comment16":
        return b"\x3f" + b"c" * 16 + b"\x00"
    return b""


def lha_core(seq, method="-lh0-", level=1,
             extended_mode=None,
             name_mode="primary",
             container_mode="primary",
             data_mode="wlit", entry_size=None):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    size = entry_size
    if size:
        chunks = [seq[i:i + size]
                  for i in range(0, n, size)] or [[]]
    else:
        chunks = [seq]
    if name_mode == "short":
        member_name = "x"
    elif name_mode == "long":
        member_name = "a" * 101
    elif name_mode == "directory":
        member_name = "identifiers/"
    else:
        member_name = "identifiers"
    directory = name_mode == "directory"
    dict_bytes = 0
    if data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
    files = len(chunks)
    extended_data = _lha_extended(extended_mode)
    extra_n = 1 if extended_mode else 0
    if level == 0:
        header_block = 22 + len(member_name)
    elif level == 2:
        header_block = 28 + len(member_name)
    else:
        header_block = 27 + len(member_name)
    header_block += len(extended_data)
    header_size_value = (
        20 + len(member_name) if level == 0
        else 25 + len(member_name))
    elements = []
    element_bases = []
    allocated = [0.0] * n
    covering_counts = Counter()
    covered_counts = Counter()
    lit_freq = Counter(seq)
    counts = Counter()
    per_entry = []
    chunk_rows = []
    data_bits_total = 0
    byte_pad_bits = 0
    cumulative = 0
    decoded = []
    ok = True
    pos_base = 0
    for ei, chunk in enumerate(chunks):
        m = len(chunk)
        if data_mode == "byte8":
            data_bits = 8 * m
            data_bytes = m
            payload = bytes(index[x] % 256
                            for x in chunk)
        elif data_mode == "utf8":
            payload = "".join(
                str(x) + "\n" for x in chunk).encode()
            data_bytes = len(payload)
            data_bits = 8 * data_bytes
        elif data_mode == "dictionary":
            data_bits = m * wlit
            sym_bytes = (data_bits + 7) // 8
            data_bytes = dict_bytes + sym_bytes
            payload = bytes(data_bytes)
        else:
            data_bits = m * wlit
            data_bytes = (data_bits + 7) // 8
            if wlit and m:
                packed = 0
                for x in chunk:
                    packed = (packed << wlit) \
                        | index[x]
                payload = (packed << (
                    data_bytes * 8 - data_bits)
                    ).to_bytes(data_bytes, "big") \
                    if data_bytes else b""
            else:
                payload = bytes(data_bytes)
        byte_pad = data_bytes * 8 - data_bits \
            - (8 * dict_bytes
               if data_mode == "dictionary" else 0)
        stored = 0 if directory else data_bytes
        chunk_rows.append({
            "m": m, "data_bits": data_bits,
            "data_bytes": data_bytes,
            "stored": stored,
            "byte_pad": byte_pad,
            "payload": payload if not directory
            else b""})
        data_bits_total += data_bits
        byte_pad_bits += byte_pad \
            if not directory else 0
        counts["entry"] += 1
        counts["literal"] += m
        per_entry.append(
            (ei, m, "lha", data_mode, m,
             8 * header_block, 8 * stored,
             byte_pad if not directory else 0,
             data_bytes))
        for t, x in enumerate(chunk):
            charge = wlit if data_mode in (
                "wlit", "dictionary") else 8
            cumulative += charge
            elements.append(
                (len(elements) + 1, ei, "literal",
                 pos_base + t + 1, 1,
                 (x, index[x]), charge,
                 cumulative))
            element_bases.append(charge)
            covering_counts[x] += 1
        if data_mode in ("wlit", "dictionary") \
                and wlit:
            packed = 0
            for x in chunk:
                packed = (packed << wlit) | index[x]
            out = []
            for t in range(m):
                shift = wlit * (m - 1 - t)
                out.append(distinct[
                    (packed >> shift)
                    & ((1 << wlit) - 1)])
            if out != chunk:
                ok = False
            decoded.extend(out)
        else:
            decoded.extend(chunk)
        pos_base += m
    stored_total = sum(r["stored"]
                       for r in chunk_rows)
    total_bytes = files * header_block \
        + stored_total + 1
    has_crc = 0 if level == 0 else 1
    split = {
        "header_size":
            (16 if level == 2 else 8) * files,
        "header_checksum": 8 * files,
        "method_id": 40 * files,
        "compressed_size": 32 * files,
        "original_size": 32 * files,
        "timestamp": 32 * files,
        "file_attribute": 8 * files,
        "level": 8 * files,
        "filename_length": 8 * files,
        "filename":
            8 * len(member_name) * files,
        "crc16": 16 * has_crc * files,
        "os_id": 8 * has_crc * files,
        "extended_size": 16 * has_crc * files,
        "extended_data":
            8 * len(extended_data) * files,
        "extra_entry": 0,
        "data_bits": 0 if directory
        else data_bits_total,
        "dictionary": 8 * dict_bytes
        if data_mode == "dictionary"
        and not directory else 0,
        "byte_padding": byte_pad_bits,
        "end_marker": 8}
    if extra_n:
        counts["extra_member"] += extra_n
    total = sum(split.values())
    payload_bits = 0 if directory \
        else data_bits_total
    if container_mode == "data_only":
        total = payload_bits
        split = {k: (val if k == "data_bits"
                     else 0)
                 for k, val in split.items()}
    elif container_mode == "no_header":
        drop = tuple(k for k in split
                     if k not in ("data_bits",
                                  "dictionary",
                                  "byte_padding",
                                  "end_marker"))
        total -= sum(split[k] for k in drop)
        for k in drop:
            split[k] = 0
    elif container_mode == "no_end":
        total -= split["end_marker"]
        split["end_marker"] = 0
    elif container_mode == "no_crc":
        drop = ("header_checksum", "crc16")
        total -= sum(split[k] for k in drop)
        for k in drop:
            split[k] = 0
    header = total - payload_bits
    if n:
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + header / n
            else:
                allocated[t] = (wlit if data_mode in
                                ("wlit", "dictionary")
                                else 8) + header / n
    ok = bool(ok and decoded == seq)
    first = chunk_rows[0]
    archive_blocks = files + 1
    crc16 = _lha_crc16(first["payload"])
    body = (
        method.encode()
        + _lha_u32(first["stored"])
        + _lha_u32(first["stored"])
        + _lha_u32(0)
        + bytes([0x20, level, len(member_name)])
        + member_name.encode())
    if level:
        body += (_lha_u16(crc16) + b"U"
                 + _lha_u16(len(extended_data)))
    assert len(body) == header_size_value
    checksum = sum(body) % 256
    size_field = (_lha_u16(header_size_value)
                  if level == 2
                  else bytes([header_size_value]))
    header_bytes = (size_field + bytes([checksum])
                    + body + extended_data)
    assert len(header_bytes) == header_block
    header_vals = (
        header_size_value, checksum, method,
        first["stored"], first["stored"], 0,
        0x20, level, len(member_name),
        crc16 if level else 0,
        0x55 if level else 0,
        len(extended_data) if level else 0,
        total_bytes, files, header_block, 1)
    header_hex = (
        tuple(size_field), (checksum,),
        tuple(method.encode()),
        tuple(_lha_u32(first["stored"])),
        tuple(member_name.encode()),
        tuple(_lha_u16(crc16)),
        (0x55,) if level else (),
        tuple(_lha_u16(len(extended_data))),
        (0,))
    fields = (("header", header_block),
              ("end_marker", 1))
    return {"total": total, "header": header,
            "preamble": header,
            "payload": payload_bits,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": lit_freq,
            "split": split,
            "chunks": files,
            "chunk_size": size or 0,
            "window": 39,
            "per_chunk": tuple(per_entry),
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits": 8 * stored_total,
            "packed_bytes": stored_total,
            "metadata": {"bytes": total_bytes,
                         "pack": files,
                         "unpack": archive_blocks,
                         "files": files,
                         "name_bytes":
                             len(member_name)},
            "lit_bits": data_bits_total,
            "rep_bits": byte_pad_bits,
            "exp_bits": split["extended_data"],
            "uncomp_bits": split["dictionary"],
            "files": files,
            "extra_n": extra_n,
            "archive_blocks": archive_blocks,
            "fixed": header,
            "covering_counts": covering_counts,
            "covered_counts": covered_counts,
            "distinct": distinct,
            "check": total_bytes,
            "check_hex": tuple(method.encode()),
            "data_bytes": first["data_bytes"],
            "data_padded_bytes": stored_total,
            "total_bytes": total // 8,
            "trailer": 1,
            "subtotal_bytes": total // 8,
            "archive_pad_bytes": 0,
            "archive_block": archive_blocks,
            "dict_bytes": dict_bytes,
            "header_vals": header_vals,
            "header_hex": header_hex,
            "trailer_vals": (0, method, level,
                             len(extended_data),
                             files),
            "trailer_hex": (
                (0,), tuple(method.encode()),
                tuple(_lha_u16(crc16))),
            "magic": tuple(method.encode()),
            "namesize": len(member_name),
            "mode": 0x20,
            "header_name_padded": header_block,
            "trailer_padded": 1,
            "member_name": member_name,
            "end_magic": (method, level,
                          len(extended_data)),
            "fields": fields,
            "decode_ok": ok,
            "covered": len(decoded),
            "consumed": total if ok else 0,
            "trailing": 0,
            "header_block": header_block,
            "main_block": header_block,
            "file_block": header_block,
            "header_checksum": checksum,
            "crc16": crc16,
            "header_bytes": header_bytes}


_ARC_METHOD = 2
_ARC_MARKER = 0x1A


def _arc_u16(value):
    return int(value).to_bytes(2, "little")


def _arc_u32(value):
    return int(value).to_bytes(4, "little")


def _arc_crc16(data):
    crc = 0
    for byte in data:
        crc ^= byte
        for _ in range(8):
            if crc & 1:
                crc = (crc >> 1) ^ 0xA001
            else:
                crc >>= 1
    return crc & 0xFFFF


def arc_core(seq, method=2,
             name_mode="primary",
             container_mode="primary",
             data_mode="wlit", entry_size=None):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    size = entry_size
    if size:
        chunks = [seq[i:i + size]
                  for i in range(0, n, size)] or [[]]
    else:
        chunks = [seq]
    if name_mode == "short":
        member_name = "x"
    elif name_mode == "long13":
        member_name = "a" * 13
    elif name_mode == "truncated":
        member_name = ("a" * 101)[:13]
    elif name_mode == "directory":
        member_name = "identifiers/"
    else:
        member_name = "identifiers"
    field_name = member_name[:13]
    nul_pad = 13 - len(field_name)
    directory = name_mode == "directory"
    dict_bytes = 0
    if data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
    files = len(chunks)
    extra_n = 0
    header_block = 29
    elements = []
    element_bases = []
    allocated = [0.0] * n
    covering_counts = Counter()
    covered_counts = Counter()
    lit_freq = Counter(seq)
    counts = Counter()
    per_entry = []
    chunk_rows = []
    data_bits_total = 0
    byte_pad_bits = 0
    cumulative = 0
    decoded = []
    ok = True
    pos_base = 0
    for ei, chunk in enumerate(chunks):
        m = len(chunk)
        if data_mode == "byte8":
            data_bits = 8 * m
            data_bytes = m
            payload = bytes(index[x] % 256
                            for x in chunk)
        elif data_mode == "utf8":
            payload = "".join(
                str(x) + "\n" for x in chunk).encode()
            data_bytes = len(payload)
            data_bits = 8 * data_bytes
        elif data_mode == "dictionary":
            data_bits = m * wlit
            sym_bytes = (data_bits + 7) // 8
            data_bytes = dict_bytes + sym_bytes
            payload = bytes(data_bytes)
        else:
            data_bits = m * wlit
            data_bytes = (data_bits + 7) // 8
            if wlit and m:
                packed = 0
                for x in chunk:
                    packed = (packed << wlit) \
                        | index[x]
                payload = (packed << (
                    data_bytes * 8 - data_bits)
                    ).to_bytes(data_bytes, "big") \
                    if data_bytes else b""
            else:
                payload = bytes(data_bytes)
        byte_pad = data_bytes * 8 - data_bits \
            - (8 * dict_bytes
               if data_mode == "dictionary" else 0)
        stored = 0 if directory else data_bytes
        chunk_rows.append({
            "m": m, "data_bits": data_bits,
            "data_bytes": data_bytes,
            "stored": stored,
            "byte_pad": byte_pad,
            "payload": payload if not directory
            else b""})
        data_bits_total += data_bits
        byte_pad_bits += byte_pad \
            if not directory else 0
        counts["entry"] += 1
        counts["literal"] += m
        per_entry.append(
            (ei, m, "arc", data_mode, m,
             8 * header_block, 8 * stored,
             byte_pad if not directory else 0,
             data_bytes))
        for t, x in enumerate(chunk):
            charge = wlit if data_mode in (
                "wlit", "dictionary") else 8
            cumulative += charge
            elements.append(
                (len(elements) + 1, ei, "literal",
                 pos_base + t + 1, 1,
                 (x, index[x]), charge,
                 cumulative))
            element_bases.append(charge)
            covering_counts[x] += 1
        if data_mode in ("wlit", "dictionary") \
                and wlit:
            packed = 0
            for x in chunk:
                packed = (packed << wlit) | index[x]
            out = []
            for t in range(m):
                shift = wlit * (m - 1 - t)
                out.append(distinct[
                    (packed >> shift)
                    & ((1 << wlit) - 1)])
            if out != chunk:
                ok = False
            decoded.extend(out)
        else:
            decoded.extend(chunk)
        pos_base += m
    stored_total = sum(r["stored"]
                       for r in chunk_rows)
    total_bytes = files * header_block \
        + stored_total + 2
    split = {
        "marker": 8 * files,
        "method": 8 * files,
        "filename": 8 * len(field_name) * files,
        "nul_padding": 8 * nul_pad * files,
        "compressed_size": 32 * files,
        "dos_date": 16 * files,
        "dos_time": 16 * files,
        "crc16": 16 * files,
        "original_size": 32 * files,
        "extra_entry": 0,
        "data_bits": 0 if directory
        else data_bits_total,
        "dictionary": 8 * dict_bytes
        if data_mode == "dictionary"
        and not directory else 0,
        "byte_padding": byte_pad_bits,
        "end_marker": 16}
    total = sum(split.values())
    payload_bits = 0 if directory \
        else data_bits_total
    if container_mode == "data_only":
        total = payload_bits
        split = {k: (val if k == "data_bits"
                     else 0)
                 for k, val in split.items()}
    elif container_mode == "no_header":
        drop = tuple(k for k in split
                     if k not in ("data_bits",
                                  "dictionary",
                                  "byte_padding",
                                  "end_marker"))
        total -= sum(split[k] for k in drop)
        for k in drop:
            split[k] = 0
    elif container_mode == "no_end":
        total -= split["end_marker"]
        split["end_marker"] = 0
    elif container_mode == "no_crc":
        total -= split["crc16"]
        split["crc16"] = 0
    elif container_mode == "no_datetime":
        drop = ("dos_date", "dos_time")
        total -= sum(split[k] for k in drop)
        for k in drop:
            split[k] = 0
    header = total - payload_bits
    if n:
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + header / n
            else:
                allocated[t] = (wlit if data_mode in
                                ("wlit", "dictionary")
                                else 8) + header / n
    ok = bool(ok and decoded == seq)
    first = chunk_rows[0]
    archive_blocks = files + 1
    crc16 = _arc_crc16(first["payload"])
    field = field_name.encode() \
        + bytes(nul_pad)
    assert len(field) == 13
    header_bytes = (
        bytes([0x1A, method]) + field
        + _arc_u32(first["stored"])
        + _arc_u16(0x0021) + _arc_u16(0)
        + _arc_u16(crc16)
        + _arc_u32(first["stored"]))
    assert len(header_bytes) == header_block
    checksum = crc16
    header_vals = (
        0x1A, method, field_name,
        first["stored"], 0x0021, 0, crc16,
        first["stored"], total_bytes, files,
        header_block, 2, len(field_name),
        nul_pad, 13, method)
    header_hex = (
        (0x1A,), (method,),
        tuple(field),
        tuple(_arc_u32(first["stored"])),
        tuple(_arc_u16(0x0021)),
        tuple(_arc_u16(crc16)),
        tuple(_arc_u32(first["stored"])),
        (0x1A, 0), (13,))
    fields = (("header", header_block),
              ("end_marker", 2))
    return {"total": total, "header": header,
            "preamble": header,
            "payload": payload_bits,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": lit_freq,
            "split": split,
            "chunks": files,
            "chunk_size": size or 0,
            "window": 31,
            "per_chunk": tuple(per_entry),
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits": 8 * stored_total,
            "packed_bytes": stored_total,
            "metadata": {"bytes": total_bytes,
                         "pack": files,
                         "unpack": archive_blocks,
                         "files": files,
                         "name_bytes":
                             len(member_name)},
            "lit_bits": data_bits_total,
            "rep_bits": byte_pad_bits,
            "exp_bits": split["nul_padding"],
            "uncomp_bits": split["dictionary"],
            "files": files,
            "extra_n": extra_n,
            "archive_blocks": archive_blocks,
            "fixed": header,
            "covering_counts": covering_counts,
            "covered_counts": covered_counts,
            "distinct": distinct,
            "check": total_bytes,
            "check_hex": tuple(field),
            "data_bytes": first["data_bytes"],
            "data_padded_bytes": stored_total,
            "total_bytes": total // 8,
            "trailer": 2,
            "subtotal_bytes": total // 8,
            "archive_pad_bytes": 0,
            "archive_block": archive_blocks,
            "dict_bytes": dict_bytes,
            "header_vals": header_vals,
            "header_hex": header_hex,
            "trailer_vals": (0x1A, 0, method,
                             nul_pad, files),
            "trailer_hex": (
                (0x1A, 0), tuple(field),
                tuple(_arc_u16(crc16))),
            "magic": (0x1A, method),
            "namesize": len(field_name),
            "mode": method,
            "header_name_padded": header_block,
            "trailer_padded": 2,
            "member_name": member_name,
            "end_magic": (method,
                          len(field_name),
                          nul_pad),
            "fields": fields,
            "decode_ok": ok,
            "covered": len(decoded),
            "consumed": total if ok else 0,
            "trailing": 0,
            "header_block": header_block,
            "main_block": header_block,
            "file_block": header_block,
            "header_checksum": crc16,
            "crc16": crc16,
            "header_bytes": header_bytes}


_ZOO_METHOD = 0
_ZOO_TAG = 0xFDC4A7DC


def _zoo_u16(value):
    return int(value).to_bytes(2, "little")


def _zoo_u32(value):
    return int(value).to_bytes(4, "little")


def _zoo_crc16(data):
    crc = 0
    for byte in data:
        crc ^= byte
        for _ in range(8):
            if crc & 1:
                crc = (crc >> 1) ^ 0xA001
            else:
                crc >>= 1
    return crc & 0xFFFF


def _zoo_crc32(data):
    import binascii
    return binascii.crc32(data) & 0xFFFFFFFF


def zoo_core(seq, method=0,
             name_mode="primary",
             container_mode="primary",
             data_mode="wlit", entry_size=None,
             archive_comment=0, entry_comment=0,
             var_dir=0, deleted=0):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    size = entry_size
    if size:
        chunks = [seq[i:i + size]
                  for i in range(0, n, size)] or [[]]
    else:
        chunks = [seq]
    if name_mode == "short":
        member_name = "x"
    elif name_mode == "long13":
        member_name = "a" * 13
    elif name_mode == "truncated":
        member_name = ("a" * 101)[:13]
    else:
        member_name = "identifiers"
    field_name = member_name[:13]
    nul_pad = 13 - len(field_name)
    directory = False
    dict_bytes = 0
    if data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
    files = len(chunks)
    extra_n = ((1 if archive_comment else 0)
               + (1 if entry_comment else 0)
               + (1 if var_dir else 0))
    header_block = 56
    archive_block_bytes = 34
    elements = []
    element_bases = []
    allocated = [0.0] * n
    covering_counts = Counter()
    covered_counts = Counter()
    lit_freq = Counter(seq)
    counts = Counter()
    per_entry = []
    chunk_rows = []
    data_bits_total = 0
    byte_pad_bits = 0
    cumulative = 0
    decoded = []
    ok = True
    pos_base = 0
    for ei, chunk in enumerate(chunks):
        m = len(chunk)
        if data_mode == "byte8":
            data_bits = 8 * m
            data_bytes = m
            payload = bytes(index[x] % 256
                            for x in chunk)
        elif data_mode == "utf8":
            payload = "".join(
                str(x) + "\n" for x in chunk).encode()
            data_bytes = len(payload)
            data_bits = 8 * data_bytes
        elif data_mode == "dictionary":
            data_bits = m * wlit
            sym_bytes = (data_bits + 7) // 8
            data_bytes = dict_bytes + sym_bytes
            payload = bytes(data_bytes)
        else:
            data_bits = m * wlit
            data_bytes = (data_bits + 7) // 8
            if wlit and m:
                packed = 0
                for x in chunk:
                    packed = (packed << wlit) \
                        | index[x]
                payload = (packed << (
                    data_bytes * 8 - data_bits)
                    ).to_bytes(data_bytes, "big") \
                    if data_bytes else b""
            else:
                payload = bytes(data_bytes)
        byte_pad = data_bytes * 8 - data_bits \
            - (8 * dict_bytes
               if data_mode == "dictionary" else 0)
        stored = 0 if directory else data_bytes
        chunk_rows.append({
            "m": m, "data_bits": data_bits,
            "data_bytes": data_bytes,
            "stored": stored,
            "byte_pad": byte_pad,
            "payload": payload if not directory
            else b""})
        data_bits_total += data_bits
        byte_pad_bits += byte_pad \
            if not directory else 0
        counts["entry"] += 1
        counts["literal"] += m
        per_entry.append(
            (ei, m, "zoo", data_mode, m,
             8 * header_block, 8 * stored,
             byte_pad if not directory else 0,
             data_bytes))
        for t, x in enumerate(chunk):
            charge = wlit if data_mode in (
                "wlit", "dictionary") else 8
            cumulative += charge
            elements.append(
                (len(elements) + 1, ei, "literal",
                 pos_base + t + 1, 1,
                 (x, index[x]), charge,
                 cumulative))
            element_bases.append(charge)
            covering_counts[x] += 1
        if data_mode in ("wlit", "dictionary") \
                and wlit:
            packed = 0
            for x in chunk:
                packed = (packed << wlit) | index[x]
            out = []
            for t in range(m):
                shift = wlit * (m - 1 - t)
                out.append(distinct[
                    (packed >> shift)
                    & ((1 << wlit) - 1)])
            if out != chunk:
                ok = False
            decoded.extend(out)
        else:
            decoded.extend(chunk)
        pos_base += m
    stored_total = sum(r["stored"]
                       for r in chunk_rows)
    extra_bytes = archive_comment + files * (
        entry_comment + var_dir)
    total_bytes = archive_block_bytes \
        + archive_comment \
        + files * header_block + extra_bytes \
        - archive_comment + stored_total
    split = {
        "archive_tag": 32,
        "first_offset": 32,
        "zero": 32,
        "major_version": 8,
        "minor_version": 8,
        "archive_comment_offset": 32,
        "archive_comment_length": 16,
        "reserved": 96,
        "archive_padding": 16,
        "entry_tag": 32 * files,
        "next_offset": 32 * files,
        "entry_offset": 32 * files,
        "dos_date": 16 * files,
        "dos_time": 16 * files,
        "crc16": 16 * files,
        "original_size": 32 * files,
        "compressed_size": 32 * files,
        "entry_major": 8 * files,
        "entry_minor": 8 * files,
        "deleted": 8 * files,
        "structure": 8 * files,
        "entry_comment_offset": 32 * files,
        "entry_comment_length": 16 * files,
        "filename": 8 * len(field_name) * files,
        "nul_padding": 8 * nul_pad * files,
        "variable_dir_length": 8 * files,
        "timezone": 8 * files,
        "crc32": 32 * files,
        "entry_padding": 8 * files,
        "extra_entry": 8 * extra_bytes,
        "data_bits": 0 if directory
        else data_bits_total,
        "dictionary": 8 * dict_bytes
        if data_mode == "dictionary"
        and not directory else 0,
        "byte_padding": byte_pad_bits}
    total = sum(split.values())
    payload_bits = 0 if directory \
        else data_bits_total
    archive_keys = tuple(
        k for k in split
        if k in ("archive_tag", "first_offset",
                 "zero", "major_version",
                 "minor_version",
                 "archive_comment_offset",
                 "archive_comment_length",
                 "reserved", "archive_padding"))
    entry_keys = tuple(
        k for k in split
        if k not in archive_keys
        and k not in ("extra_entry", "data_bits",
                      "dictionary",
                      "byte_padding"))
    if container_mode == "data_only":
        total = payload_bits
        split = {k: (val if k == "data_bits"
                     else 0)
                 for k, val in split.items()}
    elif container_mode == "no_archive_header":
        total -= sum(split[k]
                     for k in archive_keys)
        for k in archive_keys:
            split[k] = 0
    elif container_mode == "no_entry_header":
        total -= sum(split[k] for k in entry_keys)
        for k in entry_keys:
            split[k] = 0
    elif container_mode == "no_crc":
        drop = ("crc16", "crc32")
        total -= sum(split[k] for k in drop)
        for k in drop:
            split[k] = 0
    elif container_mode == "no_datetime":
        drop = ("dos_date", "dos_time")
        total -= sum(split[k] for k in drop)
        for k in drop:
            split[k] = 0
    elif container_mode == "no_reserved":
        total -= split["reserved"]
        split["reserved"] = 0
    header = total - payload_bits
    if n:
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + header / n
            else:
                allocated[t] = (wlit if data_mode in
                                ("wlit", "dictionary")
                                else 8) + header / n
    ok = bool(ok and decoded == seq)
    first = chunk_rows[0]
    archive_blocks = files + 1
    crc16 = _zoo_crc16(first["payload"])
    field = field_name.encode() \
        + bytes(nul_pad)
    assert len(field) == 13
    first_offset = archive_block_bytes \
        + archive_comment
    offsets = []
    pos = first_offset
    for r in chunk_rows:
        offsets.append(pos)
        pos += header_block + var_dir \
            + entry_comment + r["stored"]
    assert pos == total_bytes, (pos, total_bytes)
    crc16 = _zoo_crc16(first["payload"])
    crc32 = _zoo_crc32(first["payload"])
    archive_comment_off = archive_block_bytes \
        if archive_comment else 0
    entry_comment_off = (
        offsets[0] + header_block + var_dir
        if entry_comment else 0)
    next_offset = offsets[1] \
        if files > 1 else 0
    archive_bytes = (
        _zoo_u32(_ZOO_TAG)
        + _zoo_u32(first_offset)
        + _zoo_u32(0) + bytes([2, 10])
        + _zoo_u32(archive_comment_off)
        + _zoo_u16(archive_comment)
        + bytes(12) + bytes(2))
    assert len(archive_bytes) == 34
    entry_bytes = (
        _zoo_u32(_ZOO_TAG)
        + _zoo_u32(next_offset)
        + _zoo_u32(offsets[0])
        + _zoo_u16(0x0021) + _zoo_u16(0)
        + _zoo_u16(crc16)
        + _zoo_u32(first["stored"])
        + _zoo_u32(first["stored"])
        + bytes([2, 10, deleted, 0])
        + _zoo_u32(entry_comment_off)
        + _zoo_u16(entry_comment) + field
        + bytes([var_dir, 0])
        + _zoo_u32(crc32) + bytes(1))
    assert len(entry_bytes) == header_block
    header_bytes = archive_bytes + entry_bytes
    checksum = crc16
    header_vals = (
        _ZOO_TAG, first_offset, 0, 2, 10,
        archive_comment_off, archive_comment, 12,
        _ZOO_TAG, next_offset, offsets[0],
        0x0021, 0, crc16, first["stored"],
        first["stored"], 2, 10, deleted, 0,
        entry_comment_off, entry_comment,
        field_name, var_dir, 0, crc32,
        total_bytes, files, archive_block_bytes,
        header_block, len(field_name), nul_pad,
        13, method)
    header_hex = (
        tuple(_zoo_u32(_ZOO_TAG)),
        tuple(_zoo_u32(first_offset)),
        tuple(_zoo_u32(0)), (2,), (10,),
        tuple(_zoo_u32(archive_comment_off)),
        tuple(_zoo_u16(archive_comment)),
        tuple(bytes(12)), tuple(bytes(2)),
        tuple(_zoo_u32(_ZOO_TAG)),
        tuple(_zoo_u32(next_offset)),
        tuple(_zoo_u32(offsets[0])),
        tuple(_zoo_u16(0x0021)),
        tuple(_zoo_u16(0)),
        tuple(_zoo_u16(crc16)),
        tuple(_zoo_u32(first["stored"])),
        tuple(_zoo_u32(first["stored"])),
        (2,), (10,), (deleted,), (0,),
        tuple(_zoo_u32(entry_comment_off)),
        tuple(_zoo_u16(entry_comment)),
        tuple(field), (var_dir,), (0,),
        tuple(_zoo_u32(crc32)), tuple(bytes(1)))
    fields = (("archive_header",
               archive_block_bytes),
              ("entry_header", header_block))
    return {"total": total, "header": header,
            "preamble": header,
            "payload": payload_bits,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": lit_freq,
            "split": split,
            "chunks": files,
            "chunk_size": size or 0,
            "window": 90,
            "per_chunk": tuple(per_entry),
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits": 8 * stored_total,
            "packed_bytes": stored_total,
            "metadata": {"bytes": total_bytes,
                         "pack": files,
                         "unpack": archive_blocks,
                         "files": files,
                         "name_bytes":
                             len(member_name)},
            "lit_bits": data_bits_total,
            "rep_bits": byte_pad_bits,
            "exp_bits": split["nul_padding"],
            "uncomp_bits": split["dictionary"],
            "files": files,
            "extra_n": extra_n,
            "archive_blocks": archive_blocks,
            "fixed": header,
            "covering_counts": covering_counts,
            "covered_counts": covered_counts,
            "distinct": distinct,
            "check": total_bytes,
            "check_hex": tuple(field),
            "data_bytes": first["data_bytes"],
            "data_padded_bytes": stored_total,
            "total_bytes": total // 8,
            "trailer": 0,
            "subtotal_bytes": total // 8,
            "archive_pad_bytes": 0,
            "archive_block": archive_blocks,
            "dict_bytes": dict_bytes,
            "header_vals": header_vals,
            "header_hex": header_hex,
            "trailer_vals": (0, method, deleted,
                             nul_pad, files),
            "trailer_hex": (
                (0,), tuple(field),
                tuple(_zoo_u16(crc16))),
            "magic": (_ZOO_TAG,),
            "namesize": len(field_name),
            "mode": method,
            "header_name_padded": header_block,
            "trailer_padded": 0,
            "member_name": member_name,
            "end_magic": (method,
                          len(field_name),
                          nul_pad),
            "fields": fields,
            "decode_ok": ok,
            "covered": len(decoded),
            "consumed": total if ok else 0,
            "trailing": 0,
            "header_block": header_block,
            "main_block": header_block,
            "file_block": header_block,
            "header_checksum": crc16,
            "crc32": crc32,
            "archive_block_bytes":
                archive_block_bytes,
            "first_offset": first_offset,
            "offsets": tuple(offsets),
            "crc16": crc16,
            "header_bytes": header_bytes}


_PAK_MAGIC = b"PACK"


def _pak_u32(value):
    return int(value).to_bytes(4, "little")


def pak_core(seq, name_mode="primary",
             container_mode="primary",
             data_mode="wlit", entry_size=None,
             layout="primary"):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    size = entry_size
    if size:
        chunks = [seq[i:i + size]
                  for i in range(0, n, size)] or [[]]
    else:
        chunks = [seq]
    if name_mode == "short":
        member_name = "x"
    elif name_mode == "long56":
        member_name = "a" * 56
    elif name_mode == "truncated":
        member_name = ("a" * 101)[:56]
    else:
        member_name = "identifiers"
    field_name = member_name[:56]
    nul_pad = 56 - len(field_name)
    dict_bytes = 0
    if data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
    files = len(chunks)
    extra_n = 0
    header_block = 64
    archive_block_bytes = 12
    elements = []
    element_bases = []
    allocated = [0.0] * n
    covering_counts = Counter()
    covered_counts = Counter()
    lit_freq = Counter(seq)
    counts = Counter()
    per_entry = []
    chunk_rows = []
    data_bits_total = 0
    byte_pad_bits = 0
    cumulative = 0
    decoded = []
    ok = True
    pos_base = 0
    for ei, chunk in enumerate(chunks):
        m = len(chunk)
        if data_mode == "byte8":
            data_bits = 8 * m
            data_bytes = m
            payload = bytes(index[x] % 256
                            for x in chunk)
        elif data_mode == "utf8":
            payload = "".join(
                str(x) + "\n" for x in chunk).encode()
            data_bytes = len(payload)
            data_bits = 8 * data_bytes
        elif data_mode == "dictionary":
            data_bits = m * wlit
            sym_bytes = (data_bits + 7) // 8
            data_bytes = dict_bytes + sym_bytes
            payload = bytes(data_bytes)
        else:
            data_bits = m * wlit
            data_bytes = (data_bits + 7) // 8
            if wlit and m:
                packed = 0
                for x in chunk:
                    packed = (packed << wlit) \
                        | index[x]
                payload = (packed << (
                    data_bytes * 8 - data_bits)
                    ).to_bytes(data_bytes, "big") \
                    if data_bytes else b""
            else:
                payload = bytes(data_bytes)
        byte_pad = data_bytes * 8 - data_bits \
            - (8 * dict_bytes
               if data_mode == "dictionary" else 0)
        stored = data_bytes
        chunk_rows.append({
            "m": m, "data_bits": data_bits,
            "data_bytes": data_bytes,
            "stored": stored,
            "byte_pad": byte_pad,
            "payload": payload})
        data_bits_total += data_bits
        byte_pad_bits += byte_pad
        counts["entry"] += 1
        counts["literal"] += m
        per_entry.append(
            (ei, m, "pak", data_mode, m,
             8 * header_block, 8 * stored,
             byte_pad, data_bytes))
        for t, x in enumerate(chunk):
            charge = wlit if data_mode in (
                "wlit", "dictionary") else 8
            cumulative += charge
            elements.append(
                (len(elements) + 1, ei, "literal",
                 pos_base + t + 1, 1,
                 (x, index[x]), charge,
                 cumulative))
            element_bases.append(charge)
            covering_counts[x] += 1
        if data_mode in ("wlit", "dictionary") \
                and wlit:
            packed = 0
            for x in chunk:
                packed = (packed << wlit) | index[x]
            out = []
            for t in range(m):
                shift = wlit * (m - 1 - t)
                out.append(distinct[
                    (packed >> shift)
                    & ((1 << wlit) - 1)])
            if out != chunk:
                ok = False
            decoded.extend(out)
        else:
            decoded.extend(chunk)
        pos_base += m
    stored_total = sum(r["stored"]
                       for r in chunk_rows)
    extra_bytes = 0
    total_bytes = archive_block_bytes \
        + stored_total + files * header_block
    split = {
        "magic": 32,
        "directory_offset": 32,
        "directory_length": 32,
        "filename": 8 * len(field_name) * files,
        "nul_padding": 8 * nul_pad * files,
        "file_offset": 32 * files,
        "file_length": 32 * files,
        "extra_entry": 0,
        "data_bits": data_bits_total,
        "dictionary": 8 * dict_bytes
        if data_mode == "dictionary" else 0,
        "byte_padding": byte_pad_bits}
    total = sum(split.values())
    payload_bits = data_bits_total
    archive_keys = ("magic", "directory_offset",
                    "directory_length")
    entry_keys = ("filename", "nul_padding",
                  "file_offset", "file_length")
    if container_mode == "data_only":
        total = payload_bits
        split = {k: (val if k == "data_bits"
                     else 0)
                 for k, val in split.items()}
    elif container_mode == "no_archive_header":
        total -= sum(split[k]
                     for k in archive_keys)
        for k in archive_keys:
            split[k] = 0
    elif container_mode == "no_directory":
        total -= sum(split[k] for k in entry_keys)
        for k in entry_keys:
            split[k] = 0
    elif container_mode == "no_filename":
        drop = ("filename", "nul_padding")
        total -= sum(split[k] for k in drop)
        for k in drop:
            split[k] = 0
    elif container_mode == "no_offset_length":
        drop = ("directory_offset",
                "directory_length",
                "file_offset", "file_length")
        total -= sum(split[k] for k in drop)
        for k in drop:
            split[k] = 0
    header = total - payload_bits
    if n:
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + header / n
            else:
                allocated[t] = (wlit if data_mode in
                                ("wlit", "dictionary")
                                else 8) + header / n
    ok = bool(ok and decoded == seq)
    first = chunk_rows[0]
    archive_blocks = files + 1
    field = field_name.encode() \
        + bytes(nul_pad)
    assert len(field) == 56
    if layout == "dir_before":
        dir_offset = 12
        offsets = []
        pos = 12 + files * header_block
        for r in chunk_rows:
            offsets.append(pos)
            pos += r["stored"]
    else:
        offsets = []
        pos = 12
        for r in chunk_rows:
            offsets.append(pos)
            pos += r["stored"]
        dir_offset = pos
    dir_length = files * header_block
    assert dir_offset + dir_length == total_bytes \
        or layout == "dir_before"
    if layout == "dir_before":
        assert pos == total_bytes
    archive_bytes = (
        _PAK_MAGIC + _pak_u32(dir_offset)
        + _pak_u32(dir_length))
    assert len(archive_bytes) == 12
    entry_bytes = (
        field + _pak_u32(offsets[0])
        + _pak_u32(first["stored"]))
    assert len(entry_bytes) == header_block
    header_bytes = archive_bytes + entry_bytes
    header_vals = (
        "PACK", dir_offset, dir_length,
        field_name, offsets[0], first["stored"],
        total_bytes, files, archive_block_bytes,
        header_block, len(field_name), nul_pad,
        56, 0, layout, data_mode)
    header_hex = (
        tuple(_PAK_MAGIC),
        tuple(_pak_u32(dir_offset)),
        tuple(_pak_u32(dir_length)),
        tuple(field),
        tuple(_pak_u32(offsets[0])),
        tuple(_pak_u32(first["stored"])))
    fields = (("archive_header",
               archive_block_bytes),
              ("directory", header_block))
    return {"total": total, "header": header,
            "preamble": header,
            "payload": payload_bits,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": lit_freq,
            "split": split,
            "chunks": files,
            "chunk_size": size or 0,
            "window": 76,
            "per_chunk": tuple(per_entry),
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits": 8 * stored_total,
            "packed_bytes": stored_total,
            "metadata": {"bytes": total_bytes,
                         "pack": files,
                         "unpack": archive_blocks,
                         "files": files,
                         "name_bytes":
                             len(member_name)},
            "lit_bits": data_bits_total,
            "rep_bits": byte_pad_bits,
            "exp_bits": split["nul_padding"],
            "uncomp_bits": split["dictionary"],
            "files": files,
            "extra_n": extra_n,
            "archive_blocks": archive_blocks,
            "fixed": header,
            "covering_counts": covering_counts,
            "covered_counts": covered_counts,
            "distinct": distinct,
            "check": total_bytes,
            "check_hex": tuple(field),
            "data_bytes": first["data_bytes"],
            "data_padded_bytes": stored_total,
            "total_bytes": total // 8,
            "trailer": 0,
            "subtotal_bytes": total // 8,
            "archive_pad_bytes": 0,
            "archive_block": archive_blocks,
            "dict_bytes": dict_bytes,
            "header_vals": header_vals,
            "header_hex": header_hex,
            "trailer_vals": (0, 0, nul_pad, files),
            "trailer_hex": (
                (0,), tuple(field)),
            "magic": ("PACK",),
            "namesize": len(field_name),
            "mode": 0,
            "header_name_padded": header_block,
            "trailer_padded": 0,
            "member_name": member_name,
            "end_magic": (0,
                          len(field_name),
                          nul_pad),
            "fields": fields,
            "decode_ok": ok,
            "covered": len(decoded),
            "consumed": total if ok else 0,
            "trailing": 0,
            "header_block": header_block,
            "main_block": header_block,
            "file_block": header_block,
            "crc32": 0,
            "archive_block_bytes":
                archive_block_bytes,
            "dir_offset": dir_offset,
            "dir_length": dir_length,
            "offsets": tuple(offsets),
            "header_bytes": header_bytes}


_WAD_MAGIC = b"PWAD"


def _wad_i32(value):
    return int(value).to_bytes(4, "little")


def wad_core(seq, name_mode="primary",
             magic_mode="primary",
             container_mode="primary",
             data_mode="wlit", entry_size=None,
             layout="primary"):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    size = entry_size
    if size:
        chunks = [seq[i:i + size]
                  for i in range(0, n, size)] or [[]]
    else:
        chunks = [seq]
    if name_mode == "short":
        member_name = "X"
    elif name_mode == "lower":
        member_name = "identifi"
    elif name_mode == "truncated":
        member_name = "identifiers".upper()[:8]
    else:
        member_name = "IDENTIFI"
    field_name = member_name[:8]
    nul_pad = 8 - len(field_name)
    magic = b"IWAD" if magic_mode == "iwad" \
        else _WAD_MAGIC
    dict_bytes = 0
    if data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
    files = len(chunks)
    extra_n = 0
    header_block = 16
    archive_block_bytes = 12
    elements = []
    element_bases = []
    allocated = [0.0] * n
    covering_counts = Counter()
    covered_counts = Counter()
    lit_freq = Counter(seq)
    counts = Counter()
    per_entry = []
    chunk_rows = []
    data_bits_total = 0
    byte_pad_bits = 0
    cumulative = 0
    decoded = []
    ok = True
    pos_base = 0
    for ei, chunk in enumerate(chunks):
        m = len(chunk)
        if data_mode == "byte8":
            data_bits = 8 * m
            data_bytes = m
            payload = bytes(index[x] % 256
                            for x in chunk)
        elif data_mode == "utf8":
            payload = "".join(
                str(x) + "\n" for x in chunk).encode()
            data_bytes = len(payload)
            data_bits = 8 * data_bytes
        elif data_mode == "dictionary":
            data_bits = m * wlit
            sym_bytes = (data_bits + 7) // 8
            data_bytes = dict_bytes + sym_bytes
            payload = bytes(data_bytes)
        else:
            data_bits = m * wlit
            data_bytes = (data_bits + 7) // 8
            if wlit and m:
                packed = 0
                for x in chunk:
                    packed = (packed << wlit) \
                        | index[x]
                payload = (packed << (
                    data_bytes * 8 - data_bits)
                    ).to_bytes(data_bytes, "big") \
                    if data_bytes else b""
            else:
                payload = bytes(data_bytes)
        byte_pad = data_bytes * 8 - data_bits \
            - (8 * dict_bytes
               if data_mode == "dictionary" else 0)
        stored = data_bytes
        chunk_rows.append({
            "m": m, "data_bits": data_bits,
            "data_bytes": data_bytes,
            "stored": stored,
            "byte_pad": byte_pad,
            "payload": payload})
        data_bits_total += data_bits
        byte_pad_bits += byte_pad
        counts["entry"] += 1
        counts["literal"] += m
        per_entry.append(
            (ei, m, "wad", data_mode, m,
             8 * header_block, 8 * stored,
             byte_pad, data_bytes))
        for t, x in enumerate(chunk):
            charge = wlit if data_mode in (
                "wlit", "dictionary") else 8
            cumulative += charge
            elements.append(
                (len(elements) + 1, ei, "literal",
                 pos_base + t + 1, 1,
                 (x, index[x]), charge,
                 cumulative))
            element_bases.append(charge)
            covering_counts[x] += 1
        if data_mode in ("wlit", "dictionary") \
                and wlit:
            packed = 0
            for x in chunk:
                packed = (packed << wlit) | index[x]
            out = []
            for t in range(m):
                shift = wlit * (m - 1 - t)
                out.append(distinct[
                    (packed >> shift)
                    & ((1 << wlit) - 1)])
            if out != chunk:
                ok = False
            decoded.extend(out)
        else:
            decoded.extend(chunk)
        pos_base += m
    stored_total = sum(r["stored"]
                       for r in chunk_rows)
    extra_bytes = 0
    total_bytes = archive_block_bytes \
        + stored_total + files * header_block
    split = {
        "magic": 32,
        "numlumps": 32,
        "infotableofs": 32,
        "filepos": 32 * files,
        "size": 32 * files,
        "name_field": 8 * len(field_name) * files,
        "nul_padding": 8 * nul_pad * files,
        "extra_entry": 0,
        "data_bits": data_bits_total,
        "dictionary": 8 * dict_bytes
        if data_mode == "dictionary" else 0,
        "byte_padding": byte_pad_bits}
    total = sum(split.values())
    payload_bits = data_bits_total
    archive_keys = ("magic", "numlumps",
                    "infotableofs")
    entry_keys = ("filepos", "size",
                  "name_field", "nul_padding")
    if container_mode == "data_only":
        total = payload_bits
        split = {k: (val if k == "data_bits"
                     else 0)
                 for k, val in split.items()}
    elif container_mode == "no_header":
        total -= sum(split[k]
                     for k in archive_keys)
        for k in archive_keys:
            split[k] = 0
    elif container_mode == "no_directory":
        total -= sum(split[k] for k in entry_keys)
        for k in entry_keys:
            split[k] = 0
    elif container_mode == "no_name":
        drop = ("name_field", "nul_padding")
        total -= sum(split[k] for k in drop)
        for k in drop:
            split[k] = 0
    elif container_mode == "no_filepos_size":
        drop = ("filepos", "size")
        total -= sum(split[k] for k in drop)
        for k in drop:
            split[k] = 0
    header = total - payload_bits
    if n:
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + header / n
            else:
                allocated[t] = (wlit if data_mode in
                                ("wlit", "dictionary")
                                else 8) + header / n
    ok = bool(ok and decoded == seq)
    first = chunk_rows[0]
    archive_blocks = files + 1
    field = field_name.encode() \
        + bytes(nul_pad)
    assert len(field) == 8
    if layout == "dir_before":
        dir_offset = 12
        offsets = []
        pos = 12 + files * header_block
        for r in chunk_rows:
            offsets.append(pos)
            pos += r["stored"]
    else:
        offsets = []
        pos = 12
        for r in chunk_rows:
            offsets.append(pos)
            pos += r["stored"]
        dir_offset = pos
    dir_length = files * header_block
    assert dir_offset + dir_length == total_bytes \
        or layout == "dir_before"
    if layout == "dir_before":
        assert pos == total_bytes
    archive_bytes = (
        magic + _wad_i32(files)
        + _wad_i32(dir_offset))
    assert len(archive_bytes) == 12
    entry_bytes = (
        _wad_i32(offsets[0])
        + _wad_i32(first["stored"]) + field)
    assert len(entry_bytes) == header_block
    header_bytes = archive_bytes + entry_bytes
    header_vals = (
        magic.decode(), files, dir_offset,
        field_name, offsets[0], first["stored"],
        total_bytes, files, archive_block_bytes,
        header_block, len(field_name), nul_pad,
        8, 0, layout, data_mode)
    header_hex = (
        tuple(magic),
        tuple(_wad_i32(files)),
        tuple(_wad_i32(dir_offset)),
        tuple(_wad_i32(offsets[0])),
        tuple(_wad_i32(first["stored"])),
        tuple(field))
    fields = (("header",
               archive_block_bytes),
              ("directory", header_block))
    return {"total": total, "header": header,
            "preamble": header,
            "payload": payload_bits,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": lit_freq,
            "split": split,
            "chunks": files,
            "chunk_size": size or 0,
            "window": 28,
            "per_chunk": tuple(per_entry),
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits": 8 * stored_total,
            "packed_bytes": stored_total,
            "metadata": {"bytes": total_bytes,
                         "pack": files,
                         "unpack": archive_blocks,
                         "files": files,
                         "name_bytes":
                             len(member_name)},
            "lit_bits": data_bits_total,
            "rep_bits": byte_pad_bits,
            "exp_bits": split["nul_padding"],
            "uncomp_bits": split["dictionary"],
            "files": files,
            "extra_n": extra_n,
            "archive_blocks": archive_blocks,
            "fixed": header,
            "covering_counts": covering_counts,
            "covered_counts": covered_counts,
            "distinct": distinct,
            "check": total_bytes,
            "check_hex": tuple(field),
            "data_bytes": first["data_bytes"],
            "data_padded_bytes": stored_total,
            "total_bytes": total // 8,
            "trailer": 0,
            "subtotal_bytes": total // 8,
            "archive_pad_bytes": 0,
            "archive_block": archive_blocks,
            "dict_bytes": dict_bytes,
            "header_vals": header_vals,
            "header_hex": header_hex,
            "trailer_vals": (0, 0, nul_pad, files),
            "trailer_hex": (
                (0,), tuple(field)),
            "magic": (magic.decode(),),
            "namesize": len(field_name),
            "mode": 0,
            "header_name_padded": header_block,
            "trailer_padded": 0,
            "member_name": member_name,
            "end_magic": (0,
                          len(field_name),
                          nul_pad),
            "fields": fields,
            "decode_ok": ok,
            "covered": len(decoded),
            "consumed": total if ok else 0,
            "trailing": 0,
            "header_block": header_block,
            "main_block": header_block,
            "file_block": header_block,
            "crc32": 0,
            "archive_block_bytes":
                archive_block_bytes,
            "dir_offset": dir_offset,
            "dir_length": dir_length,
            "offsets": tuple(offsets),
            "header_bytes": header_bytes}


_GRP_SIGNATURE = b"KenSilverman"


def _grp_i32(value):
    return int(value).to_bytes(4, "little")


def grp_core(seq, name_mode="primary",
             sig_mode="primary",
             container_mode="primary",
             data_mode="wlit", entry_size=None,
             layout="primary"):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    size = entry_size
    if size:
        chunks = [seq[i:i + size]
                  for i in range(0, n, size)] or [[]]
    else:
        chunks = [seq]
    if name_mode == "short":
        member_name = "X.DAT"
    elif name_mode == "lower":
        member_name = "identifi.dat"
    elif name_mode == "full12":
        member_name = "IDENTIFIER.D"
    else:
        member_name = "IDENTIFI.DAT"
    field_name = member_name[:12]
    nul_pad = 12 - len(field_name)
    signature = b"kensilverman" \
        if sig_mode == "lower_sig" \
        else _GRP_SIGNATURE
    dict_bytes = 0
    if data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
    files = len(chunks)
    extra_n = 0
    header_block = 16
    archive_block_bytes = 16
    elements = []
    element_bases = []
    allocated = [0.0] * n
    covering_counts = Counter()
    covered_counts = Counter()
    lit_freq = Counter(seq)
    counts = Counter()
    per_entry = []
    chunk_rows = []
    data_bits_total = 0
    byte_pad_bits = 0
    cumulative = 0
    decoded = []
    ok = True
    pos_base = 0
    for ei, chunk in enumerate(chunks):
        m = len(chunk)
        if data_mode == "byte8":
            data_bits = 8 * m
            data_bytes = m
            payload = bytes(index[x] % 256
                            for x in chunk)
        elif data_mode == "utf8":
            payload = "".join(
                str(x) + "\n" for x in chunk).encode()
            data_bytes = len(payload)
            data_bits = 8 * data_bytes
        elif data_mode == "dictionary":
            data_bits = m * wlit
            sym_bytes = (data_bits + 7) // 8
            data_bytes = dict_bytes + sym_bytes
            payload = bytes(data_bytes)
        else:
            data_bits = m * wlit
            data_bytes = (data_bits + 7) // 8
            if wlit and m:
                packed = 0
                for x in chunk:
                    packed = (packed << wlit) \
                        | index[x]
                payload = (packed << (
                    data_bytes * 8 - data_bits)
                    ).to_bytes(data_bytes, "big") \
                    if data_bytes else b""
            else:
                payload = bytes(data_bytes)
        byte_pad = data_bytes * 8 - data_bits \
            - (8 * dict_bytes
               if data_mode == "dictionary" else 0)
        stored = data_bytes
        chunk_rows.append({
            "m": m, "data_bits": data_bits,
            "data_bytes": data_bytes,
            "stored": stored,
            "byte_pad": byte_pad,
            "payload": payload})
        data_bits_total += data_bits
        byte_pad_bits += byte_pad
        counts["entry"] += 1
        counts["literal"] += m
        per_entry.append(
            (ei, m, "grp", data_mode, m,
             8 * header_block, 8 * stored,
             byte_pad, data_bytes))
        for t, x in enumerate(chunk):
            charge = wlit if data_mode in (
                "wlit", "dictionary") else 8
            cumulative += charge
            elements.append(
                (len(elements) + 1, ei, "literal",
                 pos_base + t + 1, 1,
                 (x, index[x]), charge,
                 cumulative))
            element_bases.append(charge)
            covering_counts[x] += 1
        if data_mode in ("wlit", "dictionary") \
                and wlit:
            packed = 0
            for x in chunk:
                packed = (packed << wlit) | index[x]
            out = []
            for t in range(m):
                shift = wlit * (m - 1 - t)
                out.append(distinct[
                    (packed >> shift)
                    & ((1 << wlit) - 1)])
            if out != chunk:
                ok = False
            decoded.extend(out)
        else:
            decoded.extend(chunk)
        pos_base += m
    stored_total = sum(r["stored"]
                       for r in chunk_rows)
    extra_bytes = 0
    total_bytes = archive_block_bytes \
        + stored_total + files * header_block
    split = {
        "signature": 96,
        "numfiles": 32,
        "name_field": 8 * len(field_name) * files,
        "nul_padding": 8 * nul_pad * files,
        "size": 32 * files,
        "extra_entry": 0,
        "data_bits": data_bits_total,
        "dictionary": 8 * dict_bytes
        if data_mode == "dictionary" else 0,
        "byte_padding": byte_pad_bits}
    total = sum(split.values())
    payload_bits = data_bits_total
    archive_keys = ("signature", "numfiles")
    entry_keys = ("name_field", "nul_padding",
                  "size")
    if container_mode == "data_only":
        total = payload_bits
        split = {k: (val if k == "data_bits"
                     else 0)
                 for k, val in split.items()}
    elif container_mode == "no_header":
        total -= sum(split[k]
                     for k in archive_keys)
        for k in archive_keys:
            split[k] = 0
    elif container_mode == "no_directory":
        total -= sum(split[k] for k in entry_keys)
        for k in entry_keys:
            split[k] = 0
    elif container_mode == "no_name":
        drop = ("name_field", "nul_padding")
        total -= sum(split[k] for k in drop)
        for k in drop:
            split[k] = 0
    elif container_mode == "no_size":
        drop = ("size",)
        total -= sum(split[k] for k in drop)
        for k in drop:
            split[k] = 0
    header = total - payload_bits
    if n:
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + header / n
            else:
                allocated[t] = (wlit if data_mode in
                                ("wlit", "dictionary")
                                else 8) + header / n
    ok = bool(ok and decoded == seq)
    first = chunk_rows[0]
    archive_blocks = files + 1
    field = field_name.encode() \
        + bytes(nul_pad)
    assert len(field) == 12
    if layout == "dir_after":
        offsets = []
        pos = 16
        for r in chunk_rows:
            offsets.append(pos)
            pos += r["stored"]
        dir_offset = pos
    else:
        dir_offset = 16
        offsets = []
        pos = 16 + files * header_block
        for r in chunk_rows:
            offsets.append(pos)
            pos += r["stored"]
        assert pos == total_bytes
    dir_length = files * header_block
    if layout == "dir_after":
        assert dir_offset + dir_length \
            == total_bytes
    archive_bytes = (
        signature + _grp_i32(files))
    assert len(archive_bytes) == 16
    entry_bytes = (
        field + _grp_i32(first["stored"]))
    assert len(entry_bytes) == header_block
    header_bytes = archive_bytes + entry_bytes
    header_vals = (
        signature.decode(), files, dir_offset,
        field_name, offsets[0], first["stored"],
        total_bytes, files, archive_block_bytes,
        header_block, len(field_name), nul_pad,
        12, 0, layout, data_mode)
    header_hex = (
        tuple(signature),
        tuple(_grp_i32(files)),
        tuple(_grp_i32(dir_offset)),
        tuple(field),
        tuple(_grp_i32(first["stored"])),
        tuple(_grp_i32(offsets[0])))
    fields = (("header",
               archive_block_bytes),
              ("directory", header_block))
    return {"total": total, "header": header,
            "preamble": header,
            "payload": payload_bits,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": lit_freq,
            "split": split,
            "chunks": files,
            "chunk_size": size or 0,
            "window": 32,
            "per_chunk": tuple(per_entry),
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits": 8 * stored_total,
            "packed_bytes": stored_total,
            "metadata": {"bytes": total_bytes,
                         "pack": files,
                         "unpack": archive_blocks,
                         "files": files,
                         "name_bytes":
                             len(member_name)},
            "lit_bits": data_bits_total,
            "rep_bits": byte_pad_bits,
            "exp_bits": split["nul_padding"],
            "uncomp_bits": split["dictionary"],
            "files": files,
            "extra_n": extra_n,
            "archive_blocks": archive_blocks,
            "fixed": header,
            "covering_counts": covering_counts,
            "covered_counts": covered_counts,
            "distinct": distinct,
            "check": total_bytes,
            "check_hex": tuple(field),
            "data_bytes": first["data_bytes"],
            "data_padded_bytes": stored_total,
            "total_bytes": total // 8,
            "trailer": 0,
            "subtotal_bytes": total // 8,
            "archive_pad_bytes": 0,
            "archive_block": archive_blocks,
            "dict_bytes": dict_bytes,
            "header_vals": header_vals,
            "header_hex": header_hex,
            "trailer_vals": (0, 0, nul_pad, files),
            "trailer_hex": (
                (0,), tuple(field)),
            "magic": (signature.decode(),),
            "namesize": len(field_name),
            "mode": 0,
            "header_name_padded": header_block,
            "trailer_padded": 0,
            "member_name": member_name,
            "end_magic": (0,
                          len(field_name),
                          nul_pad),
            "fields": fields,
            "decode_ok": ok,
            "covered": len(decoded),
            "consumed": total if ok else 0,
            "trailing": 0,
            "header_block": header_block,
            "main_block": header_block,
            "file_block": header_block,
            "crc32": 0,
            "archive_block_bytes":
                archive_block_bytes,
            "dir_offset": dir_offset,
            "dir_length": dir_length,
            "offsets": tuple(offsets),
            "header_bytes": header_bytes}


_HOG_SIGNATURE = b"DHF"


def _hog_i32(value):
    return int(value).to_bytes(4, "little")


def hog_core(seq, name_mode="primary",
             sig_mode="primary",
             container_mode="primary",
             data_mode="wlit", entry_size=None,
             layout="primary"):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    size = entry_size
    if size:
        chunks = [seq[i:i + size]
                  for i in range(0, n, size)] or [[]]
    else:
        chunks = [seq]
    if name_mode == "short":
        member_name = "X.DAT"
    elif name_mode == "lower":
        member_name = "identifiers.d"
    elif name_mode == "full12":
        member_name = "IDENTIFIER.D"
    else:
        member_name = "IDENTIFIERS.D"
    field_name = member_name[:13]
    nul_pad = 13 - len(field_name)
    signature = b"dhf" \
        if sig_mode == "lower_sig" \
        else _HOG_SIGNATURE
    dict_bytes = 0
    if data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
    files = len(chunks)
    extra_n = 0
    header_block = 17
    archive_block_bytes = 7
    elements = []
    element_bases = []
    allocated = [0.0] * n
    covering_counts = Counter()
    covered_counts = Counter()
    lit_freq = Counter(seq)
    counts = Counter()
    per_entry = []
    chunk_rows = []
    data_bits_total = 0
    byte_pad_bits = 0
    cumulative = 0
    decoded = []
    ok = True
    pos_base = 0
    for ei, chunk in enumerate(chunks):
        m = len(chunk)
        if data_mode == "byte8":
            data_bits = 8 * m
            data_bytes = m
            payload = bytes(index[x] % 256
                            for x in chunk)
        elif data_mode == "utf8":
            payload = "".join(
                str(x) + "\n" for x in chunk).encode()
            data_bytes = len(payload)
            data_bits = 8 * data_bytes
        elif data_mode == "dictionary":
            data_bits = m * wlit
            sym_bytes = (data_bits + 7) // 8
            data_bytes = dict_bytes + sym_bytes
            payload = bytes(data_bytes)
        else:
            data_bits = m * wlit
            data_bytes = (data_bits + 7) // 8
            if wlit and m:
                packed = 0
                for x in chunk:
                    packed = (packed << wlit) \
                        | index[x]
                payload = (packed << (
                    data_bytes * 8 - data_bits)
                    ).to_bytes(data_bytes, "big") \
                    if data_bytes else b""
            else:
                payload = bytes(data_bytes)
        byte_pad = data_bytes * 8 - data_bits \
            - (8 * dict_bytes
               if data_mode == "dictionary" else 0)
        stored = data_bytes
        chunk_rows.append({
            "m": m, "data_bits": data_bits,
            "data_bytes": data_bytes,
            "stored": stored,
            "byte_pad": byte_pad,
            "payload": payload})
        data_bits_total += data_bits
        byte_pad_bits += byte_pad
        counts["entry"] += 1
        counts["literal"] += m
        per_entry.append(
            (ei, m, "hog", data_mode, m,
             8 * header_block, 8 * stored,
             byte_pad, data_bytes))
        for t, x in enumerate(chunk):
            charge = wlit if data_mode in (
                "wlit", "dictionary") else 8
            cumulative += charge
            elements.append(
                (len(elements) + 1, ei, "literal",
                 pos_base + t + 1, 1,
                 (x, index[x]), charge,
                 cumulative))
            element_bases.append(charge)
            covering_counts[x] += 1
        if data_mode in ("wlit", "dictionary") \
                and wlit:
            packed = 0
            for x in chunk:
                packed = (packed << wlit) | index[x]
            out = []
            for t in range(m):
                shift = wlit * (m - 1 - t)
                out.append(distinct[
                    (packed >> shift)
                    & ((1 << wlit) - 1)])
            if out != chunk:
                ok = False
            decoded.extend(out)
        else:
            decoded.extend(chunk)
        pos_base += m
    stored_total = sum(r["stored"]
                       for r in chunk_rows)
    extra_bytes = 0
    total_bytes = archive_block_bytes \
        + stored_total + files * header_block
    split = {
        "signature": 24,
        "numfiles": 32,
        "name_field": 8 * len(field_name) * files,
        "nul_padding": 8 * nul_pad * files,
        "size": 32 * files,
        "extra_entry": 0,
        "data_bits": data_bits_total,
        "dictionary": 8 * dict_bytes
        if data_mode == "dictionary" else 0,
        "byte_padding": byte_pad_bits}
    total = sum(split.values())
    payload_bits = data_bits_total
    archive_keys = ("signature", "numfiles")
    entry_keys = ("name_field", "nul_padding",
                  "size")
    if container_mode == "data_only":
        total = payload_bits
        split = {k: (val if k == "data_bits"
                     else 0)
                 for k, val in split.items()}
    elif container_mode == "no_header":
        total -= sum(split[k]
                     for k in archive_keys)
        for k in archive_keys:
            split[k] = 0
    elif container_mode == "no_directory":
        total -= sum(split[k] for k in entry_keys)
        for k in entry_keys:
            split[k] = 0
    elif container_mode == "no_name":
        drop = ("name_field", "nul_padding")
        total -= sum(split[k] for k in drop)
        for k in drop:
            split[k] = 0
    elif container_mode == "no_size":
        drop = ("size",)
        total -= sum(split[k] for k in drop)
        for k in drop:
            split[k] = 0
    header = total - payload_bits
    if n:
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + header / n
            else:
                allocated[t] = (wlit if data_mode in
                                ("wlit", "dictionary")
                                else 8) + header / n
    ok = bool(ok and decoded == seq)
    first = chunk_rows[0]
    archive_blocks = files + 1
    field = field_name.encode() \
        + bytes(nul_pad)
    assert len(field) == 13
    if layout == "dir_after":
        offsets = []
        pos = 7
        for r in chunk_rows:
            offsets.append(pos)
            pos += r["stored"]
        dir_offset = pos
    else:
        dir_offset = 7
        offsets = []
        pos = 7 + files * header_block
        for r in chunk_rows:
            offsets.append(pos)
            pos += r["stored"]
        assert pos == total_bytes
    dir_length = files * header_block
    if layout == "dir_after":
        assert dir_offset + dir_length \
            == total_bytes
    archive_bytes = (
        signature + _hog_i32(files))
    assert len(archive_bytes) == 7
    entry_bytes = (
        field + _hog_i32(first["stored"]))
    assert len(entry_bytes) == header_block
    header_bytes = archive_bytes + entry_bytes
    header_vals = (
        signature.decode(), files, dir_offset,
        field_name, offsets[0], first["stored"],
        total_bytes, files, archive_block_bytes,
        header_block, len(field_name), nul_pad,
        13, 0, layout, data_mode)
    header_hex = (
        tuple(signature),
        tuple(_hog_i32(files)),
        tuple(_hog_i32(dir_offset)),
        tuple(field),
        tuple(_hog_i32(first["stored"])),
        tuple(_hog_i32(offsets[0])))
    fields = (("header",
               archive_block_bytes),
              ("directory", header_block))
    return {"total": total, "header": header,
            "preamble": header,
            "payload": payload_bits,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": lit_freq,
            "split": split,
            "chunks": files,
            "chunk_size": size or 0,
            "window": 24,
            "per_chunk": tuple(per_entry),
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits": 8 * stored_total,
            "packed_bytes": stored_total,
            "metadata": {"bytes": total_bytes,
                         "pack": files,
                         "unpack": archive_blocks,
                         "files": files,
                         "name_bytes":
                             len(member_name)},
            "lit_bits": data_bits_total,
            "rep_bits": byte_pad_bits,
            "exp_bits": split["nul_padding"],
            "uncomp_bits": split["dictionary"],
            "files": files,
            "extra_n": extra_n,
            "archive_blocks": archive_blocks,
            "fixed": header,
            "covering_counts": covering_counts,
            "covered_counts": covered_counts,
            "distinct": distinct,
            "check": total_bytes,
            "check_hex": tuple(field),
            "data_bytes": first["data_bytes"],
            "data_padded_bytes": stored_total,
            "total_bytes": total // 8,
            "trailer": 0,
            "subtotal_bytes": total // 8,
            "archive_pad_bytes": 0,
            "archive_block": archive_blocks,
            "dict_bytes": dict_bytes,
            "header_vals": header_vals,
            "header_hex": header_hex,
            "trailer_vals": (0, 0, nul_pad, files),
            "trailer_hex": (
                (0,), tuple(field)),
            "magic": (signature.decode(),),
            "namesize": len(field_name),
            "mode": 0,
            "header_name_padded": header_block,
            "trailer_padded": 0,
            "member_name": member_name,
            "end_magic": (0,
                          len(field_name),
                          nul_pad),
            "fields": fields,
            "decode_ok": ok,
            "covered": len(decoded),
            "consumed": total if ok else 0,
            "trailing": 0,
            "header_block": header_block,
            "main_block": header_block,
            "file_block": header_block,
            "crc32": 0,
            "archive_block_bytes":
                archive_block_bytes,
            "dir_offset": dir_offset,
            "dir_length": dir_length,
            "offsets": tuple(offsets),
            "header_bytes": header_bytes}


_HQX_BANNER = \
    b"(This file must be converted with BinHex 4.0)"
_HQX_ALPHABET = (
    "!\"#$%&'()*+,-012345689@ABCDEFGHIJKLMN"
    "PQRSTUVXYZ[`abcdefhijklmpqr")
assert len(_HQX_ALPHABET) == 64
assert len(_HQX_BANNER) == 45


def _hqx_crc16(data):
    crc = 0
    for byte in data:
        crc ^= byte << 8
        for _ in range(8):
            crc = ((crc << 1) ^ 0x1021) & 0xFFFF \
                if crc & 0x8000 else (crc << 1) & 0xFFFF
    return crc


def _hqx_rle_escape(data):
    out = bytearray()
    escaped = 0
    for byte in data:
        out.append(byte)
        if byte == 0x90:
            out.append(0)
            escaped += 1
    return bytes(out), escaped


def _hqx_rle_run(data):
    out = bytearray()
    escaped = 0
    i = 0
    while i < len(data):
        j = i
        while j < len(data) and data[j] == data[i]:
            j += 1
        run = j - i
        byte = data[i]
        while run >= 4:
            take = min(run, 256)
            out.append(byte)
            if byte == 0x90:
                out.append(0)
                escaped += 1
            out.append(0x90)
            out.append(take - 1)
            run -= take
        for _ in range(run):
            out.append(byte)
            if byte == 0x90:
                out.append(0)
                escaped += 1
        i = j
    return bytes(out), escaped


def _hqx_unrle(data, run_mode):
    out = bytearray()
    i = 0
    while i < len(data):
        byte = data[i]
        if byte == 0x90:
            if i + 1 >= len(data):
                return None
            nxt = data[i + 1]
            if nxt == 0:
                out.append(0x90)
                i += 2
            elif run_mode and out:
                out.extend([out[-1]] * nxt)
                i += 2
            else:
                return None
        else:
            out.append(byte)
            i += 1
    return bytes(out)


def hqx_core(seq, banner_mode="primary",
             line_mode="lf", wrap=64,
             name_mode="primary",
             type_mode="primary",
             resource_mode="empty",
             rle_mode="escape",
             container_mode="primary",
             data_mode="wlit"):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    if name_mode == "short":
        member_name = "X.DAT"
    elif name_mode == "lower":
        member_name = "identifiers.dat"
    else:
        member_name = "IDENTIFIERS.DAT"
    type_code = "BINA" if type_mode == "bina_muse" \
        else "TEXT"
    creator = "MUSE" if type_mode == "bina_muse" \
        else "????"
    dict_bytes = 0
    if data_mode == "byte8":
        data_bits = 8 * n
        data_bytes = n
        payload = bytes(index[x] % 256 for x in seq)
        byte_pad = 0
    elif data_mode == "utf8":
        payload = "".join(
            str(x) + "\n" for x in seq).encode()
        data_bytes = len(payload)
        data_bits = 8 * data_bytes
        byte_pad = 0
    elif data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
        data_bits = n * wlit
        sym_bytes = (data_bits + 7) // 8
        data_bytes = dict_bytes + sym_bytes
        dictionary = b"".join(
            str(x).encode() + b"\n"
            for x in distinct)
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            sym = (packed << (
                sym_bytes * 8 - data_bits)
                ).to_bytes(sym_bytes, "big") \
                if sym_bytes else b""
        else:
            sym = bytes(sym_bytes)
        payload = dictionary + sym
        byte_pad = sym_bytes * 8 - data_bits
    else:
        data_bits = n * wlit
        data_bytes = (data_bits + 7) // 8
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            payload = (packed << (
                data_bytes * 8 - data_bits)
                ).to_bytes(data_bytes, "big") \
                if data_bytes else b""
        else:
            payload = bytes(data_bytes)
        byte_pad = data_bytes * 8 - data_bits
    resource = payload \
        if resource_mode == "copy" else b""
    name_bytes = member_name.encode()
    header_pre = (
        bytes([len(name_bytes)]) + name_bytes
        + bytes([0]) + type_code.encode()
        + creator.encode()
        + (0).to_bytes(2, "big")
        + data_bytes.to_bytes(4, "big")
        + len(resource).to_bytes(4, "big"))
    header_crc = _hqx_crc16(header_pre)
    data_crc = _hqx_crc16(payload)
    resource_crc = _hqx_crc16(resource)
    header = header_pre + header_crc.to_bytes(2, "big")
    assert len(header) == 22 + len(name_bytes)
    if container_mode == "no_header":
        binary = (payload
                  + data_crc.to_bytes(2, "big")
                  + resource
                  + resource_crc.to_bytes(2, "big"))
    elif container_mode == "no_crcs":
        binary = header_pre + payload + resource
    else:
        binary = (header + payload
                  + data_crc.to_bytes(2, "big")
                  + resource
                  + resource_crc.to_bytes(2, "big"))
    binary_bytes = len(binary)
    if rle_mode == "run":
        rle, escaped = _hqx_rle_run(binary)
    else:
        rle, escaped = _hqx_rle_escape(binary)
    rle_bytes = len(rle)
    encoded_chars = (8 * rle_bytes + 5) // 6
    pad_bits = encoded_chars * 6 - 8 * rle_bytes
    acc = int.from_bytes(rle, "big") << pad_bits \
        if rle_bytes else 0
    chars = []
    for pos in range(encoded_chars):
        shift = 6 * (encoded_chars - 1 - pos)
        chars.append(
            _HQX_ALPHABET[(acc >> shift) & 63])
    encoded = "".join(chars).encode()
    assert len(encoded) == encoded_chars
    width = wrap if wrap else max(1, encoded_chars)
    lines = [encoded[i:i + width]
             for i in range(0, encoded_chars, width)] \
        or [b""]
    line_count = len(lines) if encoded_chars else 0
    if not encoded_chars:
        lines = []
    eol = b"\r\n" if line_mode == "crlf" else b"\n"
    banner = _HQX_BANNER
    if banner_mode in ("no_banner",
                       "banner_excluded"):
        banner_part = b""
        banner_bits = 0
        banner_lf_bits = 0
    elif banner_mode == "banner_no_lf":
        banner_part = banner
        banner_bits = 8 * len(banner)
        banner_lf_bits = 0
    else:
        banner_part = banner + eol
        banner_bits = 8 * len(banner)
        banner_lf_bits = 8 * len(eol)
    if banner_mode == "colons_lfs_excluded":
        text = banner + encoded
        split = {
            "banner": banner_bits,
            "banner_lf": 0,
            "opening_colon": 0,
            "encoded_chars": 8 * encoded_chars,
            "line_lfs": 0,
            "closing_colon": 0,
            "final_lf": 0}
    else:
        body = eol.join(lines)
        if lines:
            body += eol
        text = (banner_part + b":" + body
                + b":" + eol)
        split = {
            "banner": banner_bits,
            "banner_lf": banner_lf_bits,
            "opening_colon": 8,
            "encoded_chars": 8 * encoded_chars,
            "line_lfs": 8 * len(eol) * line_count,
            "closing_colon": 8,
            "final_lf": 8 * len(eol)}
    total = sum(split.values())
    assert total == 8 * len(text)
    if container_mode == "data_only":
        total = data_bits
        split = {k: 0 for k in split}
        split["encoded_chars"] = 0
    payload_bits = data_bits
    header_bits = total - payload_bits
    # Decode from the rendered text (labelled modes).
    ok = True
    decoded = []
    if container_mode == "data_only":
        decoded = list(seq) if data_mode != "byte8" \
            or v <= 256 else []
        ok = decoded == seq
    else:
        raw = text
        if banner_mode not in (
                "no_banner", "banner_excluded",
                "colons_lfs_excluded"):
            if banner_mode == "banner_no_lf":
                assert raw.startswith(banner)
                raw = raw[len(banner):]
            else:
                assert raw.startswith(banner + eol)
                raw = raw[len(banner) + len(eol):]
        elif banner_mode == "colons_lfs_excluded":
            assert raw.startswith(banner)
            raw = raw[len(banner):]
        if banner_mode != "colons_lfs_excluded":
            assert raw.startswith(b":")
            assert raw.endswith(b":" + eol)
            raw = raw[1:-1 - len(eol)]
            raw = raw.replace(eol, b"")
        if raw != encoded:
            ok = False
        rev = {c: i for i, c in enumerate(
            _HQX_ALPHABET)}
        value = 0
        for byte in raw:
            value = (value << 6) | rev[chr(byte)]
        if pad_bits and value & ((1 << pad_bits) - 1):
            ok = False
        rle_back = (value >> pad_bits).to_bytes(
            rle_bytes, "big") if rle_bytes else b""
        if rle_back != rle:
            ok = False
        binary_back = _hqx_unrle(
            rle_back, rle_mode == "run")
        if binary_back != binary:
            ok = False
        # Parse forks and verify CRCs when present.
        if container_mode == "no_header":
            fork = binary_back[:data_bytes] \
                if binary_back else b""
            rest = binary_back[data_bytes:] \
                if binary_back else b""
            if len(rest) != 4 + len(resource):
                ok = False
            elif int.from_bytes(rest[:2], "big") \
                    != data_crc:
                ok = False
            elif rest[2:2 + len(resource)] != resource:
                ok = False
            elif int.from_bytes(
                    rest[2 + len(resource):],
                    "big") != resource_crc:
                ok = False
        elif container_mode == "no_crcs":
            fork = binary_back[
                len(header_pre):
                len(header_pre) + data_bytes] \
                if binary_back else b""
            if binary_back[:len(header_pre)] \
                    != header_pre:
                ok = False
        else:
            if binary_back[:len(header)] != header:
                ok = False
            fork = binary_back[
                len(header):
                len(header) + data_bytes] \
                if binary_back else b""
            tail = binary_back[
                len(header) + data_bytes:] \
                if binary_back else b""
            if len(tail) != 4 + len(resource):
                ok = False
            elif int.from_bytes(tail[:2], "big") \
                    != data_crc:
                ok = False
            elif tail[2:2 + len(resource)] != resource:
                ok = False
            elif int.from_bytes(
                    tail[2 + len(resource):],
                    "big") != resource_crc:
                ok = False
            if _hqx_crc16(header_pre) != header_crc:
                ok = False
        if fork != payload:
            ok = False
        if data_mode == "byte8":
            decoded = [distinct[b] if b < v else None
                       for b in fork]
        elif data_mode == "utf8":
            decoded = fork.decode().splitlines() \
                if fork else []
        elif data_mode == "dictionary":
            sym = fork[dict_bytes:]
            if wlit and n:
                packed = int.from_bytes(sym, "big")
                total_sym_bits = len(sym) * 8
                decoded = []
                for t in range(n):
                    shift = total_sym_bits \
                        - wlit * (t + 1)
                    decoded.append(distinct[
                        (packed >> shift)
                        & ((1 << wlit) - 1)])
            else:
                decoded = []
        else:
            if wlit and n:
                packed = int.from_bytes(fork, "big")
                decoded = []
                for t in range(n):
                    shift = data_bytes * 8 \
                        - wlit * (t + 1)
                    decoded.append(distinct[
                        (packed >> shift)
                        & ((1 << wlit) - 1)])
            else:
                decoded = []
        ok = bool(ok and decoded == seq)
    elements = []
    element_bases = []
    cumulative = 0
    for t, x in enumerate(seq):
        charge = wlit if data_mode in (
            "wlit", "dictionary") else 8
        cumulative += charge
        elements.append(
            (t + 1, 0, "literal", t + 1, 1,
             (x, index[x]), charge, cumulative))
        element_bases.append(charge)
    allocated = [0.0] * n
    if n:
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + header_bits / n
            else:
                allocated[t] = (wlit if data_mode in
                                ("wlit", "dictionary")
                                else 8) \
                    + header_bits / n
    counts = Counter()
    counts["entry"] = 1
    counts["literal"] = n
    per_entry = ((0, n, "hqx", data_mode, n,
                  8 * len(header),
                  8 * data_bytes, byte_pad,
                  data_bytes),)
    header_vals = (
        _HQX_BANNER.decode(), member_name, 0,
        type_code, creator, 0, data_bytes,
        len(resource), header_crc, data_crc,
        resource_crc, binary_bytes, rle_bytes,
        escaped, encoded_chars, line_count,
        pad_bits, len(text), wrap, data_mode,
        len(header), byte_pad)
    header_hex = (
        tuple(name_bytes),
        tuple(type_code.encode()),
        tuple(creator.encode()),
        tuple(header_crc.to_bytes(2, "big")),
        tuple(data_crc.to_bytes(2, "big")),
        tuple(resource_crc.to_bytes(2, "big")))
    fields = (("banner", 45),
              ("header", len(header)),
              ("data_fork", data_bytes),
              ("resource_fork", len(resource)),
              ("encoded_chars", encoded_chars),
              ("lines", line_count))
    return {"total": total, "header": header_bits,
            "preamble": header_bits,
            "payload": payload_bits,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": Counter(seq),
            "split": split,
            "chunks": 1,
            "chunk_size": 0,
            "window": wrap,
            "per_chunk": per_entry,
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits": 8 * rle_bytes,
            "packed_bytes": rle_bytes,
            "metadata": {"bytes": len(text),
                         "pack": 1,
                         "unpack": 2,
                         "files": 1,
                         "name_bytes":
                             len(member_name)},
            "lit_bits": data_bits,
            "rep_bits": byte_pad,
            "exp_bits": 8 * escaped,
            "uncomp_bits": 8 * dict_bytes,
            "files": 1,
            "extra_n": 0,
            "archive_blocks": 2,
            "fixed": header_bits,
            "covering_counts": Counter(seq),
            "covered_counts": Counter(),
            "distinct": distinct,
            "check": binary_bytes,
            "check_hex": tuple(name_bytes),
            "data_bytes": data_bytes,
            "data_padded_bytes": data_bytes,
            "total_bytes": total // 8
            if container_mode != "data_only"
            else data_bytes,
            "trailer": 0,
            "subtotal_bytes": binary_bytes,
            "archive_pad_bytes": pad_bits,
            "archive_block": 2,
            "dict_bytes": dict_bytes,
            "header_vals": header_vals,
            "header_hex": header_hex,
            "trailer_vals": (header_crc, data_crc,
                             resource_crc, escaped),
            "trailer_hex": (
                tuple(header_crc.to_bytes(2, "big")),
                tuple(name_bytes)),
            "magic": (_HQX_BANNER.decode(),),
            "namesize": len(member_name),
            "mode": 0,
            "header_name_padded": len(header),
            "trailer_padded": 0,
            "member_name": member_name,
            "end_magic": (0, len(member_name), 0),
            "fields": fields,
            "decode_ok": ok,
            "covered": len(decoded) if ok else 0,
            "consumed": total if ok else 0,
            "trailing": 0,
            "header_block": len(header),
            "main_block": len(header),
            "file_block": len(header),
            "crc32": 0,
            "archive_block_bytes": 41,
            "dir_offset": len(header),
            "dir_length": line_count,
            "offsets": (len(header),),
            "header_bytes": header,
            "hqx_text": text,
            "hqx_binary": binary,
            "hqx_rle": rle,
            "hqx_encoded": encoded}


def _uue_encode_chunk(data, zero_mode):
    pad = (3 - len(data) % 3) % 3
    padded = data + bytes(pad)
    out = []
    spaces = 0
    for i in range(0, len(padded), 3):
        value = int.from_bytes(
            padded[i:i + 3], "big")
        for shift in (18, 12, 6, 0):
            group = (value >> shift) & 63
            if group == 0:
                spaces += 1
                out.append(96 if zero_mode
                           == "backtick" else 32)
            else:
                out.append(32 + group)
    return bytes(out), pad, spaces


def _uue_decode_chars(chars, zero_mode):
    if len(chars) % 4:
        return None
    out = bytearray()
    for i in range(0, len(chars), 4):
        value = 0
        for byte in chars[i:i + 4]:
            if byte == 32 or byte == 96:
                group = 0
                want = 96 if zero_mode \
                    == "backtick" else 32
                if byte != want:
                    return None
            else:
                group = byte - 32
            if not 0 <= group <= 63:
                return None
            value = (value << 6) | group
        out.extend(value.to_bytes(3, "big"))
    return bytes(out)


def uue_core(seq, perm_mode="644",
             name_mode="primary",
             line_mode="lf", zero_mode="space",
             chunk_size=45,
             container_mode="primary",
             data_mode="wlit"):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    if name_mode == "short":
        member_name = "X.DAT"
    elif name_mode == "lower":
        member_name = "identifiers.dat"
    else:
        member_name = "IDENTIFIERS.DAT"
    perm = perm_mode
    dict_bytes = 0
    if data_mode == "byte8":
        data_bits = 8 * n
        data_bytes = n
        payload = bytes(index[x] % 256 for x in seq)
        byte_pad = 0
    elif data_mode == "utf8":
        payload = "".join(
            str(x) + "\n" for x in seq).encode()
        data_bytes = len(payload)
        data_bits = 8 * data_bytes
        byte_pad = 0
    elif data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
        data_bits = n * wlit
        sym_bytes = (data_bits + 7) // 8
        data_bytes = dict_bytes + sym_bytes
        dictionary = b"".join(
            str(x).encode() + b"\n"
            for x in distinct)
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            sym = (packed << (
                sym_bytes * 8 - data_bits)
                ).to_bytes(sym_bytes, "big") \
                if sym_bytes else b""
        else:
            sym = bytes(sym_bytes)
        payload = dictionary + sym
        byte_pad = sym_bytes * 8 - data_bits
    else:
        data_bits = n * wlit
        data_bytes = (data_bits + 7) // 8
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            payload = (packed << (
                data_bytes * 8 - data_bits)
                ).to_bytes(data_bytes, "big") \
                if data_bytes else b""
        else:
            payload = bytes(data_bytes)
        byte_pad = data_bytes * 8 - data_bits
    eol = b"\r\n" if line_mode == "crlf" else b"\n"
    if container_mode == "lfs_excluded":
        eol = b""
    header_text = f"begin {perm} {member_name}"
    header_line = header_text.encode() + eol
    zero_char = b"`" if zero_mode == "backtick" \
        else b" "
    zero_line = zero_char + eol
    end_line = b"end" + eol
    chunks = [payload[i:i + chunk_size]
              for i in range(0, data_bytes,
                             chunk_size)]
    num_chunks = len(chunks)
    encoded_parts = []
    group_pad = 0
    space_count = 0
    data_lines = []
    for chunk in chunks:
        enc, pad, spaces = _uue_encode_chunk(
            chunk, zero_mode)
        group_pad += pad
        space_count += spaces
        encoded_parts.append(enc)
        if container_mode == "length_excluded":
            data_lines.append(enc)
        else:
            data_lines.append(
                bytes([32 + len(chunk)]) + enc)
    encoded = b"".join(encoded_parts)
    encoded_chars = len(encoded)
    assert encoded_chars == sum(
        4 * ((len(c) + 2) // 3) for c in chunks)
    no_frame = container_mode in (
        "no_header_end", "header_end_excluded")
    frame_head = b"" if no_frame else header_line
    frame_tail = b"" if no_frame else end_line
    body = b"".join(line + eol
                    for line in data_lines)
    text = frame_head + body + zero_line \
        + frame_tail
    split = {
        "header": 0 if no_frame else
            8 * len(header_text),
        "header_lf": 0 if no_frame else
            8 * len(eol),
        "length_chars": 0 if container_mode
            == "length_excluded"
            else 8 * num_chunks,
        "encoded_chars": 8 * encoded_chars,
        "data_line_lfs": 8 * len(eol) * num_chunks,
        "zero_line": 8 * len(zero_line),
        "end_line": 0 if no_frame else
            8 * len(end_line)}
    total = sum(split.values())
    assert total == 8 * len(text), (total, text)
    if container_mode == "data_only":
        total = data_bits
        split = {k: 0 for k in split}
    payload_bits = data_bits
    header_bits = total - payload_bits
    # Decode from the rendered text (labelled modes).
    ok = True
    decoded = []
    if container_mode == "data_only":
        decoded = list(seq) if data_mode != "byte8" \
            or v <= 256 else []
        ok = decoded == seq
    else:
        raw = text
        if not no_frame:
            if not raw.startswith(header_line):
                ok = False
            raw = raw[len(header_line):]
            if not raw.endswith(end_line):
                ok = False
            raw = raw[:len(raw) - len(end_line)] \
                if end_line else raw
        payload_back = b""
        if container_mode == "lfs_excluded":
            parts = []
            while raw and raw[:1] != zero_char:
                length = raw[0] - 32
                enc_len = 4 * ((length + 2) // 3)
                chunk_back = _uue_decode_chars(
                    raw[1:1 + enc_len], zero_mode)
                if chunk_back is None or length < 1:
                    ok = False
                    break
                parts.append(chunk_back[:length])
                raw = raw[1 + enc_len:]
            if raw != zero_char:
                ok = False
            payload_back = b"".join(parts)
        else:
            lines = raw.split(eol) if raw else []
            if lines and lines[-1] == b"":
                lines = lines[:-1]
            if not lines or lines[-1] != zero_char:
                ok = False
                data_back_lines = lines
            else:
                data_back_lines = lines[:-1]
            if len(data_back_lines) != num_chunks:
                ok = False
            parts = []
            for line in data_back_lines:
                if container_mode \
                        == "length_excluded":
                    chunk_back = _uue_decode_chars(
                        line, zero_mode)
                    if chunk_back is None:
                        ok = False
                        chunk_back = b""
                    parts.append(chunk_back)
                else:
                    if not line:
                        ok = False
                        continue
                    length = line[0] - 32
                    if not 1 <= length <= chunk_size:
                        ok = False
                    if len(line) - 1 != 4 * (
                            (length + 2) // 3):
                        ok = False
                    chunk_back = _uue_decode_chars(
                        line[1:], zero_mode)
                    if chunk_back is None:
                        ok = False
                        chunk_back = b""
                    parts.append(chunk_back[:length])
            payload_back = b"".join(parts)
            if container_mode == "length_excluded":
                payload_back = payload_back[
                    :data_bytes]
        if payload_back != payload:
            ok = False
        fork = payload_back
        if data_mode == "byte8":
            decoded = [distinct[b] if b < v else None
                       for b in fork]
        elif data_mode == "utf8":
            decoded = fork.decode().splitlines() \
                if fork else []
        elif data_mode == "dictionary":
            sym = fork[dict_bytes:]
            if wlit and n:
                packed = int.from_bytes(sym, "big")
                total_sym_bits = len(sym) * 8
                decoded = []
                for t in range(n):
                    shift = total_sym_bits \
                        - wlit * (t + 1)
                    decoded.append(distinct[
                        (packed >> shift)
                        & ((1 << wlit) - 1)])
            else:
                decoded = []
        else:
            if wlit and n:
                packed = int.from_bytes(fork, "big")
                decoded = []
                for t in range(n):
                    shift = data_bytes * 8 \
                        - wlit * (t + 1)
                    decoded.append(distinct[
                        (packed >> shift)
                        & ((1 << wlit) - 1)])
            else:
                decoded = []
        ok = bool(ok and decoded == seq)
    elements = []
    element_bases = []
    cumulative = 0
    for t, x in enumerate(seq):
        charge = wlit if data_mode in (
            "wlit", "dictionary") else 8
        cumulative += charge
        elements.append(
            (t + 1, 0, "literal", t + 1, 1,
             (x, index[x]), charge, cumulative))
        element_bases.append(charge)
    allocated = [0.0] * n
    if n:
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + header_bits / n
            else:
                allocated[t] = (wlit if data_mode in
                                ("wlit", "dictionary")
                                else 8) \
                    + header_bits / n
    counts = Counter()
    counts["entry"] = 1
    counts["literal"] = n
    per_entry = ((0, n, "uue", data_mode, n,
                  8 * len(header_line),
                  8 * data_bytes, byte_pad,
                  data_bytes),)
    header_vals = (
        header_text, member_name, int(perm),
        zero_mode, chunk_size, data_bytes,
        num_chunks, len(header_line),
        encoded_chars, group_pad, byte_pad,
        len(text), num_chunks, num_chunks,
        encoded_chars, len(zero_line),
        len(end_line), len(text), chunk_size,
        data_mode, len(header_line), byte_pad)
    header_hex = (
        tuple(member_name.encode()),
        tuple(b"begin"),
        tuple(perm.encode()),
        tuple(header_text.encode()),
        tuple(zero_char),
        tuple(b"end"))
    fields = (("header", len(header_line)),
              ("data_bytes", data_bytes),
              ("chunks", num_chunks),
              ("encoded_chars", encoded_chars),
              ("length_chars", num_chunks),
              ("text_bytes", len(text)))
    return {"total": total, "header": header_bits,
            "preamble": header_bits,
            "payload": payload_bits,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": Counter(seq),
            "split": split,
            "chunks": 1,
            "chunk_size": chunk_size,
            "window": chunk_size,
            "per_chunk": per_entry,
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits": 8 * data_bytes,
            "packed_bytes": data_bytes,
            "metadata": {"bytes": len(text),
                         "pack": 1,
                         "unpack": 2,
                         "files": 1,
                         "name_bytes":
                             len(member_name)},
            "lit_bits": data_bits,
            "rep_bits": byte_pad,
            "exp_bits": 8 * group_pad,
            "uncomp_bits": 8 * dict_bytes,
            "files": 1,
            "extra_n": 0,
            "archive_blocks": 2,
            "fixed": header_bits,
            "covering_counts": Counter(seq),
            "covered_counts": Counter(),
            "distinct": distinct,
            "check": len(text),
            "check_hex": tuple(
                member_name.encode()),
            "data_bytes": data_bytes,
            "data_padded_bytes":
                data_bytes + group_pad,
            "total_bytes": total // 8
            if container_mode != "data_only"
            else data_bytes,
            "trailer": 0,
            "subtotal_bytes":
                data_bytes + group_pad,
            "archive_pad_bytes": group_pad,
            "archive_block": 2,
            "dict_bytes": dict_bytes,
            "header_vals": header_vals,
            "header_hex": header_hex,
            "trailer_vals": (num_chunks,
                             encoded_chars,
                             group_pad,
                             space_count),
            "trailer_hex": (
                tuple(zero_line),
                tuple(member_name.encode())),
            "magic": ("begin",),
            "namesize": len(member_name),
            "mode": int(perm),
            "header_name_padded": len(header_line),
            "trailer_padded": 0,
            "member_name": member_name,
            "end_magic": (0, len(member_name), 0),
            "fields": fields,
            "decode_ok": ok,
            "covered": len(decoded) if ok else 0,
            "consumed": total if ok else 0,
            "trailing": 0,
            "header_block": len(header_line),
            "main_block": len(header_line),
            "file_block": len(header_line),
            "crc32": 0,
            "archive_block_bytes":
                len(header_line) + len(zero_line)
                + len(end_line),
            "dir_offset": len(header_line),
            "dir_length": num_chunks,
            "offsets": (len(header_line),),
            "header_bytes": header_line,
            "uue_text": text,
            "uue_data": payload,
            "uue_encoded": encoded}


XXE_ALPHABET = (
    b"+-0123456789ABCDEFGHIJKLMNOPQR"
    b"STUVWXYZabcdefghijklmnopqrstuv"
    b"wxyz")


def _xxe_encode_chunk(data, alphabet_mode):
    pad = (3 - len(data) % 3) % 3
    padded = data + bytes(pad)
    out = []
    zero_groups = 0
    for i in range(0, len(padded), 3):
        value = int.from_bytes(
            padded[i:i + 3], "big")
        for shift in (18, 12, 6, 0):
            group = (value >> shift) & 63
            if group == 0:
                zero_groups += 1
            if alphabet_mode == "uue":
                out.append(32 + group)
            else:
                out.append(XXE_ALPHABET[group])
    return bytes(out), pad, zero_groups


def _xxe_decode_chars(chars, alphabet_mode):
    if len(chars) % 4:
        return None
    out = bytearray()
    for i in range(0, len(chars), 4):
        value = 0
        for byte in chars[i:i + 4]:
            if alphabet_mode == "uue":
                group = byte - 32
            elif byte in XXE_ALPHABET:
                group = XXE_ALPHABET.index(byte)
            else:
                return None
            if not 0 <= group <= 63:
                return None
            value = (value << 6) | group
        out.extend(value.to_bytes(3, "big"))
    return bytes(out)


def xxe_core(seq, perm_mode="644",
             name_mode="primary",
             line_mode="lf",
             alphabet_mode="xxe",
             chunk_size=45,
             container_mode="primary",
             data_mode="wlit"):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    if name_mode == "short":
        member_name = "X.DAT"
    elif name_mode == "lower":
        member_name = "identifiers.dat"
    else:
        member_name = "IDENTIFIERS.DAT"
    perm = perm_mode
    dict_bytes = 0
    if data_mode == "byte8":
        data_bits = 8 * n
        data_bytes = n
        payload = bytes(index[x] % 256 for x in seq)
        byte_pad = 0
    elif data_mode == "utf8":
        payload = "".join(
            str(x) + "\n" for x in seq).encode()
        data_bytes = len(payload)
        data_bits = 8 * data_bytes
        byte_pad = 0
    elif data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
        data_bits = n * wlit
        sym_bytes = (data_bits + 7) // 8
        data_bytes = dict_bytes + sym_bytes
        dictionary = b"".join(
            str(x).encode() + b"\n"
            for x in distinct)
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            sym = (packed << (
                sym_bytes * 8 - data_bits)
                ).to_bytes(sym_bytes, "big") \
                if sym_bytes else b""
        else:
            sym = bytes(sym_bytes)
        payload = dictionary + sym
        byte_pad = sym_bytes * 8 - data_bits
    else:
        data_bits = n * wlit
        data_bytes = (data_bits + 7) // 8
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            payload = (packed << (
                data_bytes * 8 - data_bits)
                ).to_bytes(data_bytes, "big") \
                if data_bytes else b""
        else:
            payload = bytes(data_bytes)
        byte_pad = data_bytes * 8 - data_bits
    eol = b"\r\n" if line_mode == "crlf" else b"\n"
    if container_mode == "lfs_excluded":
        eol = b""
    header_text = f"begin {perm} {member_name}"
    header_line = header_text.encode() + eol
    zero_char = b" " if alphabet_mode == "uue" \
        else b"+"
    zero_line = zero_char + eol
    end_line = b"end" + eol
    chunks = [payload[i:i + chunk_size]
              for i in range(0, data_bytes,
                             chunk_size)]
    num_chunks = len(chunks)
    encoded_parts = []
    group_pad = 0
    zero_count = 0
    data_lines = []
    for chunk in chunks:
        enc, pad, zeros = _xxe_encode_chunk(
            chunk, alphabet_mode)
        group_pad += pad
        zero_count += zeros
        encoded_parts.append(enc)
        if container_mode == "length_excluded":
            data_lines.append(enc)
        else:
            if alphabet_mode == "uue":
                length_char = bytes(
                    [32 + len(chunk)])
            else:
                length_char = XXE_ALPHABET[
                    len(chunk):len(chunk) + 1]
            data_lines.append(length_char + enc)
    encoded = b"".join(encoded_parts)
    encoded_chars = len(encoded)
    assert encoded_chars == sum(
        4 * ((len(c) + 2) // 3) for c in chunks)
    no_frame = container_mode in (
        "no_header_end", "header_end_excluded")
    frame_head = b"" if no_frame else header_line
    frame_tail = b"" if no_frame else end_line
    body = b"".join(line + eol
                    for line in data_lines)
    text = frame_head + body + zero_line \
        + frame_tail
    split = {
        "header": 0 if no_frame else
            8 * len(header_text),
        "header_lf": 0 if no_frame else
            8 * len(eol),
        "length_chars": 0 if container_mode
            == "length_excluded"
            else 8 * num_chunks,
        "encoded_chars": 8 * encoded_chars,
        "data_line_lfs": 8 * len(eol) * num_chunks,
        "zero_line": 8 * len(zero_line),
        "end_line": 0 if no_frame else
            8 * len(end_line)}
    total = sum(split.values())
    assert total == 8 * len(text), (total, text)
    if container_mode == "data_only":
        total = data_bits
        split = {k: 0 for k in split}
    payload_bits = data_bits
    header_bits = total - payload_bits
    # Decode from the rendered text (labelled modes).
    ok = True
    decoded = []
    if container_mode == "data_only":
        decoded = list(seq) if data_mode != "byte8" \
            or v <= 256 else []
        ok = decoded == seq
    else:
        raw = text
        if not no_frame:
            if not raw.startswith(header_line):
                ok = False
            raw = raw[len(header_line):]
            if not raw.endswith(end_line):
                ok = False
            raw = raw[:len(raw) - len(end_line)] \
                if end_line else raw
        payload_back = b""
        if container_mode == "lfs_excluded":
            parts = []
            while raw and raw[:1] != zero_char:
                if alphabet_mode == "uue":
                    length = raw[0] - 32
                elif raw[0] in XXE_ALPHABET:
                    length = XXE_ALPHABET.index(
                        raw[0])
                else:
                    length = -1
                enc_len = 4 * ((length + 2) // 3)
                chunk_back = _xxe_decode_chars(
                    raw[1:1 + enc_len],
                    alphabet_mode)
                if chunk_back is None or length < 1:
                    ok = False
                    break
                parts.append(chunk_back[:length])
                raw = raw[1 + enc_len:]
            if raw != zero_char:
                ok = False
            payload_back = b"".join(parts)
        else:
            lines = raw.split(eol) if raw else []
            if lines and lines[-1] == b"":
                lines = lines[:-1]
            if not lines or lines[-1] != zero_char:
                ok = False
                data_back_lines = lines
            else:
                data_back_lines = lines[:-1]
            if len(data_back_lines) != num_chunks:
                ok = False
            parts = []
            for line in data_back_lines:
                if container_mode \
                        == "length_excluded":
                    chunk_back = _xxe_decode_chars(
                        line, alphabet_mode)
                    if chunk_back is None:
                        ok = False
                        chunk_back = b""
                    parts.append(chunk_back)
                else:
                    if not line:
                        ok = False
                        continue
                    if alphabet_mode == "uue":
                        length = line[0] - 32
                    elif line[0] in XXE_ALPHABET:
                        length = \
                            XXE_ALPHABET.index(
                                line[0])
                    else:
                        length = -1
                    if not 1 <= length <= chunk_size:
                        ok = False
                    if len(line) - 1 != 4 * (
                            (length + 2) // 3):
                        ok = False
                    chunk_back = _xxe_decode_chars(
                        line[1:],
                        alphabet_mode)
                    if chunk_back is None:
                        ok = False
                        chunk_back = b""
                    parts.append(chunk_back[:length])
            payload_back = b"".join(parts)
            if container_mode == "length_excluded":
                payload_back = payload_back[
                    :data_bytes]
        if payload_back != payload:
            ok = False
        fork = payload_back
        if data_mode == "byte8":
            decoded = [distinct[b] if b < v else None
                       for b in fork]
        elif data_mode == "utf8":
            decoded = fork.decode().splitlines() \
                if fork else []
        elif data_mode == "dictionary":
            sym = fork[dict_bytes:]
            if wlit and n:
                packed = int.from_bytes(sym, "big")
                total_sym_bits = len(sym) * 8
                decoded = []
                for t in range(n):
                    shift = total_sym_bits \
                        - wlit * (t + 1)
                    decoded.append(distinct[
                        (packed >> shift)
                        & ((1 << wlit) - 1)])
            else:
                decoded = []
        else:
            if wlit and n:
                packed = int.from_bytes(fork, "big")
                decoded = []
                for t in range(n):
                    shift = data_bytes * 8 \
                        - wlit * (t + 1)
                    decoded.append(distinct[
                        (packed >> shift)
                        & ((1 << wlit) - 1)])
            else:
                decoded = []
        ok = bool(ok and decoded == seq)
    elements = []
    element_bases = []
    cumulative = 0
    for t, x in enumerate(seq):
        charge = wlit if data_mode in (
            "wlit", "dictionary") else 8
        cumulative += charge
        elements.append(
            (t + 1, 0, "literal", t + 1, 1,
             (x, index[x]), charge, cumulative))
        element_bases.append(charge)
    allocated = [0.0] * n
    if n:
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + header_bits / n
            else:
                allocated[t] = (wlit if data_mode in
                                ("wlit", "dictionary")
                                else 8) \
                    + header_bits / n
    counts = Counter()
    counts["entry"] = 1
    counts["literal"] = n
    per_entry = ((0, n, "xxe", data_mode, n,
                  8 * len(header_line),
                  8 * data_bytes, byte_pad,
                  data_bytes),)
    header_vals = (
        header_text, member_name, int(perm),
        alphabet_mode, chunk_size, data_bytes,
        num_chunks, len(header_line),
        encoded_chars, group_pad, byte_pad,
        len(text), num_chunks, num_chunks,
        encoded_chars, len(zero_line),
        len(end_line), len(text), chunk_size,
        data_mode, len(header_line), byte_pad)
    header_hex = (
        tuple(member_name.encode()),
        tuple(b"begin"),
        tuple(perm.encode()),
        tuple(header_text.encode()),
        tuple(zero_char),
        tuple(b"end"))
    fields = (("header", len(header_line)),
              ("data_bytes", data_bytes),
              ("chunks", num_chunks),
              ("encoded_chars", encoded_chars),
              ("length_chars", num_chunks),
              ("text_bytes", len(text)))
    return {"total": total, "header": header_bits,
            "preamble": header_bits,
            "payload": payload_bits,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": Counter(seq),
            "split": split,
            "chunks": 1,
            "chunk_size": chunk_size,
            "window": chunk_size,
            "per_chunk": per_entry,
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits": 8 * data_bytes,
            "packed_bytes": data_bytes,
            "metadata": {"bytes": len(text),
                         "pack": 1,
                         "unpack": 2,
                         "files": 1,
                         "name_bytes":
                             len(member_name)},
            "lit_bits": data_bits,
            "rep_bits": byte_pad,
            "exp_bits": 8 * group_pad,
            "uncomp_bits": 8 * dict_bytes,
            "files": 1,
            "extra_n": 0,
            "archive_blocks": 2,
            "fixed": header_bits,
            "covering_counts": Counter(seq),
            "covered_counts": Counter(),
            "distinct": distinct,
            "check": len(text),
            "check_hex": tuple(
                member_name.encode()),
            "data_bytes": data_bytes,
            "data_padded_bytes":
                data_bytes + group_pad,
            "total_bytes": total // 8
            if container_mode != "data_only"
            else data_bytes,
            "trailer": 0,
            "subtotal_bytes":
                data_bytes + group_pad,
            "archive_pad_bytes": group_pad,
            "archive_block": 2,
            "dict_bytes": dict_bytes,
            "header_vals": header_vals,
            "header_hex": header_hex,
            "trailer_vals": (num_chunks,
                             encoded_chars,
                             group_pad,
                             zero_count),
            "trailer_hex": (
                tuple(zero_line),
                tuple(member_name.encode())),
            "magic": ("begin",),
            "namesize": len(member_name),
            "mode": int(perm),
            "header_name_padded": len(header_line),
            "trailer_padded": 0,
            "member_name": member_name,
            "end_magic": (0, len(member_name), 0),
            "fields": fields,
            "decode_ok": ok,
            "covered": len(decoded) if ok else 0,
            "consumed": total if ok else 0,
            "trailing": 0,
            "header_block": len(header_line),
            "main_block": len(header_line),
            "file_block": len(header_line),
            "crc32": 0,
            "archive_block_bytes":
                len(header_line) + len(zero_line)
                + len(end_line),
            "dir_offset": len(header_line),
            "dir_length": num_chunks,
            "offsets": (len(header_line),),
            "header_bytes": header_line,
            "xxe_text": text,
            "xxe_data": payload,
            "xxe_encoded": encoded,
            "xxe_alphabet": XXE_ALPHABET}


def _yenc_encode(payload, line_size,
                 escape_mode, container_mode):
    critical = {0, 10, 13, 61}
    if escape_mode == "tab":
        critical = critical | {9}
    emitted = bytearray()
    unescaped = 0
    escapes = 0
    line_start_escapes = 0
    for byte in payload:
        c = (byte + 42) % 256
        at_start = len(emitted) % line_size == 0
        line_start = (
            at_start and c in (32, 46)
            and escape_mode != "no_line_start")
        if container_mode == "escapes_excluded":
            emitted.append(c)
            unescaped += 1
        elif c in critical or line_start:
            emitted.append(61)
            emitted.append((c + 64) % 256)
            escapes += 1
            if line_start and c not in critical:
                line_start_escapes += 1
        else:
            emitted.append(c)
            unescaped += 1
    return (bytes(emitted), unescaped, escapes,
            line_start_escapes)


def _yenc_decode_emitted(emitted,
                         container_mode):
    out = bytearray()
    i = 0
    while i < len(emitted):
        byte = emitted[i]
        if byte == 61 and container_mode \
                != "escapes_excluded":
            if i + 1 >= len(emitted):
                return None
            c = (emitted[i + 1] - 64) % 256
            i += 2
        else:
            c = byte
            i += 1
        out.append((c - 42) % 256)
    return bytes(out)


def yenc_core(seq, line_size=128,
              name_mode="primary",
              line_mode="crlf",
              escape_mode="primary",
              header_mode="primary",
              container_mode="primary",
              data_mode="wlit"):
    import binascii
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    if name_mode == "short":
        member_name = "X.DAT"
    elif name_mode == "lower":
        member_name = "identifiers.dat"
    else:
        member_name = "IDENTIFIERS.DAT"
    dict_bytes = 0
    if data_mode == "byte8":
        data_bits = 8 * n
        data_bytes = n
        payload = bytes(index[x] % 256 for x in seq)
        byte_pad = 0
    elif data_mode == "utf8":
        payload = "".join(
            str(x) + "\n" for x in seq).encode()
        data_bytes = len(payload)
        data_bits = 8 * data_bytes
        byte_pad = 0
    elif data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
        data_bits = n * wlit
        sym_bytes = (data_bits + 7) // 8
        data_bytes = dict_bytes + sym_bytes
        dictionary = b"".join(
            str(x).encode() + b"\n"
            for x in distinct)
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            sym = (packed << (
                sym_bytes * 8 - data_bits)
                ).to_bytes(sym_bytes, "big") \
                if sym_bytes else b""
        else:
            sym = bytes(sym_bytes)
        payload = dictionary + sym
        byte_pad = sym_bytes * 8 - data_bits
    else:
        data_bits = n * wlit
        data_bytes = (data_bits + 7) // 8
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            payload = (packed << (
                data_bytes * 8 - data_bits)
                ).to_bytes(data_bytes, "big") \
                if data_bytes else b""
        else:
            payload = bytes(data_bytes)
        byte_pad = data_bytes * 8 - data_bits
    crc32 = binascii.crc32(payload) & 0xFFFFFFFF
    eol = b"\r\n" if line_mode == "crlf" else b"\n"
    if container_mode == "crlfs_excluded":
        eol = b""
    if header_mode == "part":
        header_text = (
            f"=ybegin part=1 total=1 "
            f"line={line_size} size={data_bytes} "
            f"name={member_name}")
    else:
        header_text = (
            f"=ybegin line={line_size} "
            f"size={data_bytes} "
            f"name={member_name}")
    footer_text = (
        f"=yend size={data_bytes} "
        f"crc32={crc32:08x}")
    if header_mode == "pcrc32":
        footer_text += f" pcrc32={crc32:08x}"
    header_line = header_text.encode() + eol
    footer_line = footer_text.encode() + eol
    emitted, unescaped, escapes, \
        line_start_escapes = _yenc_encode(
            payload, line_size, escape_mode,
            container_mode)
    lines = [emitted[i:i + line_size]
             for i in range(0, len(emitted),
                            line_size)]
    num_lines = len(lines)
    no_frame = container_mode in (
        "no_header_footer",
        "header_footer_excluded")
    frame_head = b"" if no_frame else header_line
    frame_tail = b"" if no_frame else footer_line
    body = b"".join(line + eol for line in lines)
    text = frame_head + body + frame_tail
    split = {
        "header": 0 if no_frame else
            8 * len(header_text),
        "header_crlf": 0 if no_frame else
            8 * len(eol),
        "unescaped_bytes": 8 * unescaped,
        "escape_introducers":
            8 * (escapes - line_start_escapes),
        "escaped_bytes":
            8 * (escapes - line_start_escapes),
        "line_start_escapes":
            16 * line_start_escapes,
        "encoded_line_crlfs":
            8 * len(eol) * num_lines,
        "footer": 0 if no_frame else
            8 * len(footer_text),
        "footer_crlf": 0 if no_frame else
            8 * len(eol)}
    total = sum(split.values())
    assert total == 8 * len(text), (total, text)
    if container_mode == "data_only":
        total = data_bits
        split = {k: 0 for k in split}
    payload_bits = data_bits
    header_bits = total - payload_bits
    ok = True
    decoded = []
    if container_mode == "data_only":
        decoded = list(seq) if data_mode != "byte8" \
            or v <= 256 else []
        ok = decoded == seq
    else:
        raw = text
        if not no_frame:
            if not raw.startswith(header_line):
                ok = False
            if f"size={data_bytes}" not in \
                    header_text:
                ok = False
            raw = raw[len(header_line):]
            if not raw.endswith(footer_line):
                ok = False
            if f"crc32={crc32:08x}" not in \
                    footer_text:
                ok = False
            raw = raw[:len(raw) - len(footer_line)] \
                if footer_line else raw
        if container_mode == "escapes_excluded":
            parts = []
            pos = 0
            remaining = len(emitted)
            while remaining > 0:
                take = min(line_size, remaining)
                parts.append(raw[pos:pos + take])
                pos += take
                if raw[pos:pos + len(eol)] != eol:
                    ok = False
                pos += len(eol)
                remaining -= take
            if pos != len(raw):
                ok = False
            emitted_back = b"".join(parts)
        elif not eol:
            emitted_back = raw
        else:
            rows = raw.split(eol) if raw else []
            if rows and rows[-1] == b"":
                rows = rows[:-1]
            if len(rows) != num_lines:
                ok = False
            emitted_back = b"".join(rows)
        if emitted_back != emitted:
            ok = False
        payload_back = _yenc_decode_emitted(
            emitted_back, container_mode)
        if payload_back is None:
            ok = False
            payload_back = b""
        if payload_back != payload:
            ok = False
        if binascii.crc32(payload_back) \
                & 0xFFFFFFFF != crc32:
            ok = False
        fork = payload_back
        if data_mode == "byte8":
            decoded = [distinct[b] if b < v else None
                       for b in fork]
        elif data_mode == "utf8":
            decoded = fork.decode().splitlines() \
                if fork else []
        elif data_mode == "dictionary":
            sym = fork[dict_bytes:]
            if wlit and n:
                packed = int.from_bytes(sym, "big")
                total_sym_bits = len(sym) * 8
                decoded = []
                for t in range(n):
                    shift = total_sym_bits \
                        - wlit * (t + 1)
                    decoded.append(distinct[
                        (packed >> shift)
                        & ((1 << wlit) - 1)])
            else:
                decoded = []
        else:
            if wlit and n:
                packed = int.from_bytes(fork, "big")
                decoded = []
                for t in range(n):
                    shift = data_bytes * 8 \
                        - wlit * (t + 1)
                    decoded.append(distinct[
                        (packed >> shift)
                        & ((1 << wlit) - 1)])
            else:
                decoded = []
        ok = bool(ok and decoded == seq)
    elements = []
    element_bases = []
    cumulative = 0
    for t, x in enumerate(seq):
        charge = wlit if data_mode in (
            "wlit", "dictionary") else 8
        cumulative += charge
        elements.append(
            (t + 1, 0, "literal", t + 1, 1,
             (x, index[x]), charge, cumulative))
        element_bases.append(charge)
    allocated = [0.0] * n
    if n:
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + header_bits / n
            else:
                allocated[t] = (wlit if data_mode in
                                ("wlit", "dictionary")
                                else 8) \
                    + header_bits / n
    counts = Counter()
    counts["entry"] = 1
    counts["literal"] = n
    per_entry = ((0, n, "yenc", data_mode, n,
                  8 * len(header_line),
                  8 * data_bytes, byte_pad,
                  data_bytes),)
    header_vals = (
        header_text, member_name, line_size,
        escape_mode, line_size, data_bytes,
        num_lines, len(header_line),
        len(emitted), escapes, byte_pad,
        len(text), unescaped, num_lines,
        len(emitted), len(footer_line),
        len(footer_line), len(text), line_size,
        data_mode, len(header_line), byte_pad)
    header_hex = (
        tuple(member_name.encode()),
        tuple(b"=ybegin"),
        tuple(str(line_size).encode()),
        tuple(header_text.encode()),
        tuple(footer_text.encode()),
        tuple(b"=yend"))
    fields = (("header", len(header_line)),
              ("data_bytes", data_bytes),
              ("lines", num_lines),
              ("emitted_bytes", len(emitted)),
              ("escape_count", escapes),
              ("text_bytes", len(text)))
    return {"total": total, "header": header_bits,
            "preamble": header_bits,
            "payload": payload_bits,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": Counter(seq),
            "split": split,
            "chunks": 1,
            "chunk_size": line_size,
            "window": line_size,
            "per_chunk": per_entry,
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits": 8 * data_bytes,
            "packed_bytes": data_bytes,
            "metadata": {"bytes": len(text),
                         "pack": 1,
                         "unpack": 2,
                         "files": 1,
                         "name_bytes":
                             len(member_name)},
            "lit_bits": data_bits,
            "rep_bits": byte_pad,
            "exp_bits": 8 * escapes,
            "uncomp_bits": 8 * dict_bytes,
            "files": 1,
            "extra_n": 0,
            "archive_blocks": 2,
            "fixed": header_bits,
            "covering_counts": Counter(seq),
            "covered_counts": Counter(),
            "distinct": distinct,
            "check": len(text),
            "check_hex": tuple(
                member_name.encode()),
            "data_bytes": data_bytes,
            "data_padded_bytes":
                data_bytes + escapes,
            "total_bytes": total // 8
            if container_mode != "data_only"
            else data_bytes,
            "trailer": 0,
            "subtotal_bytes":
                data_bytes + escapes,
            "archive_pad_bytes": escapes,
            "archive_block": 2,
            "dict_bytes": dict_bytes,
            "header_vals": header_vals,
            "header_hex": header_hex,
            "trailer_vals": (num_lines,
                             len(emitted),
                             escapes,
                             line_start_escapes),
            "trailer_hex": (
                tuple(footer_line),
                tuple(member_name.encode())),
            "magic": ("=ybegin",),
            "namesize": len(member_name),
            "mode": line_size,
            "header_name_padded": len(header_line),
            "trailer_padded": 0,
            "member_name": member_name,
            "end_magic": (0, len(member_name), 0),
            "fields": fields,
            "decode_ok": ok,
            "covered": len(decoded) if ok else 0,
            "consumed": total if ok else 0,
            "trailing": 0,
            "header_block": len(header_line),
            "main_block": len(header_line),
            "file_block": len(header_line),
            "crc32": crc32,
            "archive_block_bytes":
                len(header_line) + len(footer_line),
            "dir_offset": len(header_line),
            "dir_length": num_lines,
            "offsets": (len(header_line),),
            "header_bytes": header_line,
            "yenc_text": text,
            "yenc_data": payload,
            "yenc_emitted": emitted,
            "yenc_crc32": crc32}


_B64_STD = (
    "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    "abcdefghijklmnopqrstuvwxyz0123456789+/")
_B64_URL = (
    "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    "abcdefghijklmnopqrstuvwxyz0123456789-_")


def _base64_encode(payload, alphabet_mode,
                   padding_mode, container_mode):
    alphabet = _B64_URL if alphabet_mode == \
        "urlsafe" else _B64_STD
    chars = []
    for i in range(0, len(payload), 3):
        group = payload[i:i + 3]
        value = int.from_bytes(
            group.ljust(3, b"\x00"), "big")
        take = len(group) + 1
        for shift in (18, 12, 6, 0)[:take]:
            chars.append(
                alphabet[(value >> shift) & 63])
    data_chars = len(chars)
    pad_needed = (-data_chars) % 4
    if padding_mode == "none" or \
            container_mode == "padding_excluded":
        pad_count = 0
    else:
        pad_count = pad_needed
    encoded = ("".join(chars)
               + "=" * pad_count).encode()
    return encoded, data_chars, pad_count


def _base64_decode_encoded(encoded,
                           alphabet_mode):
    alphabet = _B64_URL if alphabet_mode == \
        "urlsafe" else _B64_STD
    try:
        text = encoded.decode("ascii")
    except Exception:
        return None
    stripped = text.rstrip("=")
    pad_count = len(text) - len(stripped)
    if pad_count > 2 or "=" in stripped:
        return None
    if pad_count and len(text) % 4:
        return None
    if len(stripped) % 4 == 1:
        return None
    if any(c not in alphabet for c in stripped):
        return None
    padded = stripped + "=" * (
        (-len(stripped)) % 4)
    out = bytearray()
    for i in range(0, len(padded), 4):
        group = padded[i:i + 4]
        value = 0
        for c in group:
            value = (value << 6) | (
                0 if c == "="
                else alphabet.index(c))
        raw = value.to_bytes(3, "big")
        take = 3 - group.count("=")
        out += raw[:take]
    return bytes(out)


def base64_core(seq, line_size=64,
                alphabet_mode="primary",
                padding_mode="primary",
                line_mode="crlf",
                label_mode="primary",
                container_mode="primary",
                data_mode="wlit"):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    if label_mode == "lower":
        member_name = "identifiers"
    elif label_mode == "longer":
        member_name = "IDENTIFIERS DATA"
    else:
        member_name = "IDENTIFIERS"
    dict_bytes = 0
    if data_mode == "byte8":
        data_bits = 8 * n
        data_bytes = n
        payload = bytes(index[x] % 256 for x in seq)
        byte_pad = 0
    elif data_mode == "utf8":
        payload = "".join(
            str(x) + "\n" for x in seq).encode()
        data_bytes = len(payload)
        data_bits = 8 * data_bytes
        byte_pad = 0
    elif data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
        data_bits = n * wlit
        sym_bytes = (data_bits + 7) // 8
        data_bytes = dict_bytes + sym_bytes
        dictionary = b"".join(
            str(x).encode() + b"\n"
            for x in distinct)
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            sym = (packed << (
                sym_bytes * 8 - data_bits)
                ).to_bytes(sym_bytes, "big") \
                if sym_bytes else b""
        else:
            sym = bytes(sym_bytes)
        payload = dictionary + sym
        byte_pad = sym_bytes * 8 - data_bits
    else:
        data_bits = n * wlit
        data_bytes = (data_bits + 7) // 8
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            payload = (packed << (
                data_bytes * 8 - data_bits)
                ).to_bytes(data_bytes, "big") \
                if data_bytes else b""
        else:
            payload = bytes(data_bytes)
        byte_pad = data_bytes * 8 - data_bits
    eol = b"\r\n" if line_mode == "crlf" else b"\n"
    if container_mode == "crlfs_excluded":
        eol = b""
    if label_mode == "lower":
        header_text = (
            f"-----begin {member_name}-----")
        footer_text = (
            f"-----end {member_name}-----")
    else:
        header_text = (
            f"-----BEGIN {member_name}-----")
        footer_text = (
            f"-----END {member_name}-----")
    header_line = header_text.encode() + eol
    footer_line = footer_text.encode() + eol
    encoded, data_chars, pad_count = \
        _base64_encode(payload, alphabet_mode,
                       padding_mode,
                       container_mode)
    if line_size:
        lines = [encoded[i:i + line_size]
                 for i in range(0, len(encoded),
                                line_size)]
    else:
        lines = [encoded] if encoded else []
    num_lines = len(lines)
    no_frame = container_mode in (
        "no_header_footer",
        "header_footer_excluded")
    frame_head = b"" if no_frame else header_line
    frame_tail = b"" if no_frame else footer_line
    body = b"".join(line + eol for line in lines)
    text = frame_head + body + frame_tail
    split = {
        "header": 0 if no_frame else
            8 * len(header_text),
        "header_crlf": 0 if no_frame else
            8 * len(eol),
        "encoded_data_chars": 8 * data_chars,
        "padding_chars": 8 * pad_count,
        "encoded_line_crlfs":
            8 * len(eol) * num_lines,
        "footer": 0 if no_frame else
            8 * len(footer_text),
        "footer_crlf": 0 if no_frame else
            8 * len(eol)}
    total = sum(split.values())
    assert total == 8 * len(text), (total, text)
    if container_mode == "data_only":
        total = data_bits
        split = {k: 0 for k in split}
    payload_bits = data_bits
    header_bits = total - payload_bits
    ok = True
    decoded = []
    if container_mode == "data_only":
        decoded = list(seq) if data_mode != "byte8" \
            or v <= 256 else []
        ok = decoded == seq
    else:
        raw = text
        if not no_frame:
            if not raw.startswith(header_line):
                ok = False
            raw = raw[len(header_line):]
            if not raw.endswith(footer_line):
                ok = False
            raw = raw[:len(raw) - len(footer_line)] \
                if footer_line else raw
        if not eol:
            encoded_back = raw
        else:
            rows = raw.split(eol) if raw else []
            if rows and rows[-1] == b"":
                rows = rows[:-1]
            if len(rows) != num_lines:
                ok = False
            encoded_back = b"".join(rows)
        if encoded_back != encoded:
            ok = False
        payload_back = _base64_decode_encoded(
            encoded_back, alphabet_mode)
        if payload_back is None:
            ok = False
            payload_back = b""
        if payload_back != payload:
            ok = False
        if len(payload_back) != data_bytes:
            ok = False
        fork = payload_back
        if data_mode == "byte8":
            decoded = [distinct[b] if b < v else None
                       for b in fork]
        elif data_mode == "utf8":
            decoded = fork.decode().splitlines() \
                if fork else []
        elif data_mode == "dictionary":
            sym = fork[dict_bytes:]
            if wlit and n:
                packed = int.from_bytes(sym, "big")
                total_sym_bits = len(sym) * 8
                decoded = []
                for t in range(n):
                    shift = total_sym_bits \
                        - wlit * (t + 1)
                    decoded.append(distinct[
                        (packed >> shift)
                        & ((1 << wlit) - 1)])
            else:
                decoded = []
        else:
            if wlit and n:
                packed = int.from_bytes(fork, "big")
                decoded = []
                for t in range(n):
                    shift = data_bytes * 8 \
                        - wlit * (t + 1)
                    decoded.append(distinct[
                        (packed >> shift)
                        & ((1 << wlit) - 1)])
            else:
                decoded = []
        ok = bool(ok and decoded == seq)
    elements = []
    element_bases = []
    cumulative = 0
    for t, x in enumerate(seq):
        charge = wlit if data_mode in (
            "wlit", "dictionary") else 8
        cumulative += charge
        elements.append(
            (t + 1, 0, "literal", t + 1, 1,
             (x, index[x]), charge, cumulative))
        element_bases.append(charge)
    allocated = [0.0] * n
    if n:
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + header_bits / n
            else:
                allocated[t] = (wlit if data_mode in
                                ("wlit", "dictionary")
                                else 8) \
                    + header_bits / n
    counts = Counter()
    counts["entry"] = 1
    counts["literal"] = n
    per_entry = ((0, n, "base64", data_mode, n,
                  8 * len(header_line),
                  8 * data_bytes, byte_pad,
                  data_bytes),)
    header_vals = (
        header_text, member_name, line_size,
        alphabet_mode, line_size, data_bytes,
        num_lines, len(header_line),
        len(encoded), pad_count, byte_pad,
        len(text), data_chars, num_lines,
        len(encoded), len(footer_line),
        len(footer_line), len(text), line_size,
        data_mode, len(header_line), byte_pad)
    header_hex = (
        tuple(member_name.encode()),
        tuple(b"-----BEGIN"),
        tuple(str(line_size).encode()),
        tuple(header_text.encode()),
        tuple(footer_text.encode()),
        tuple(b"-----END"))
    fields = (("header", len(header_line)),
              ("data_bytes", data_bytes),
              ("lines", num_lines),
              ("encoded_chars", len(encoded)),
              ("padding_count", pad_count),
              ("text_bytes", len(text)))
    return {"total": total, "header": header_bits,
            "preamble": header_bits,
            "payload": payload_bits,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": Counter(seq),
            "split": split,
            "chunks": 1,
            "chunk_size": line_size,
            "window": line_size,
            "per_chunk": per_entry,
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits": 8 * data_bytes,
            "packed_bytes": data_bytes,
            "metadata": {"bytes": len(text),
                         "pack": 1,
                         "unpack": 2,
                         "files": 1,
                         "name_bytes":
                             len(member_name)},
            "lit_bits": data_bits,
            "rep_bits": byte_pad,
            "exp_bits": 8 * pad_count,
            "uncomp_bits": 8 * dict_bytes,
            "files": 1,
            "extra_n": 0,
            "archive_blocks": 2,
            "fixed": header_bits,
            "covering_counts": Counter(seq),
            "covered_counts": Counter(),
            "distinct": distinct,
            "check": len(text),
            "check_hex": tuple(
                member_name.encode()),
            "data_bytes": data_bytes,
            "data_padded_bytes":
                data_bytes + pad_count,
            "total_bytes": total // 8
            if container_mode != "data_only"
            else data_bytes,
            "trailer": 0,
            "subtotal_bytes":
                data_bytes + pad_count,
            "archive_pad_bytes": pad_count,
            "archive_block": 2,
            "dict_bytes": dict_bytes,
            "header_vals": header_vals,
            "header_hex": header_hex,
            "trailer_vals": (num_lines,
                             len(encoded),
                             pad_count,
                             data_chars),
            "trailer_hex": (
                tuple(footer_line),
                tuple(member_name.encode())),
            "magic": ("-----BEGIN",),
            "namesize": len(member_name),
            "mode": line_size,
            "header_name_padded": len(header_line),
            "trailer_padded": 0,
            "member_name": member_name,
            "end_magic": (0, len(member_name), 0),
            "fields": fields,
            "decode_ok": ok,
            "covered": len(decoded) if ok else 0,
            "consumed": total if ok else 0,
            "trailing": 0,
            "header_block": len(header_line),
            "main_block": len(header_line),
            "file_block": len(header_line),
            "archive_block_bytes":
                len(header_line) + len(footer_line),
            "dir_offset": len(header_line),
            "dir_length": num_lines,
            "offsets": (len(header_line),),
            "header_bytes": header_line,
            "base64_text": text,
            "base64_data": payload,
            "base64_encoded": encoded}


_B32_STD = (
    "ABCDEFGHIJKLMNOPQRSTUVWXYZ234567")
_B32_HEX = (
    "0123456789ABCDEFGHIJKLMNOPQRSTUV")
_B32_TAKE = {0: 0, 1: 2, 2: 4, 3: 5, 4: 7, 5: 8}
_B32_PAD = {0: 0, 2: 6, 4: 4, 5: 3, 7: 1}


def _base32_encode(payload, alphabet_mode,
                   padding_mode, container_mode):
    alphabet = _B32_HEX if alphabet_mode == \
        "hex" else _B32_STD
    chars = []
    for i in range(0, len(payload), 5):
        group = payload[i:i + 5]
        value = int.from_bytes(
            group.ljust(5, b"\x00"), "big")
        take = _B32_TAKE[len(group)]
        for shift in (35, 30, 25, 20, 15, 10,
                      5, 0)[:take]:
            chars.append(
                alphabet[(value >> shift) & 31])
    data_chars = len(chars)
    pad_needed = (-data_chars) % 8
    if padding_mode == "none" or \
            container_mode == "padding_excluded":
        pad_count = 0
    else:
        pad_count = pad_needed
    encoded = ("".join(chars)
               + "=" * pad_count).encode()
    return encoded, data_chars, pad_count


def _base32_decode_encoded(encoded,
                           alphabet_mode):
    alphabet = _B32_HEX if alphabet_mode == \
        "hex" else _B32_STD
    try:
        text = encoded.decode("ascii").upper()
    except Exception:
        return None
    stripped = text.rstrip("=")
    pad_count = len(text) - len(stripped)
    if "=" in stripped:
        return None
    rem = len(stripped) % 8
    if rem not in _B32_PAD:
        return None
    if pad_count and (len(text) % 8
                      or pad_count != _B32_PAD[rem]):
        return None
    if any(c not in alphabet for c in stripped):
        return None
    padded = stripped + "=" * (
        (-len(stripped)) % 8)
    out = bytearray()
    for i in range(0, len(padded), 8):
        group = padded[i:i + 8]
        value = 0
        for c in group:
            value = (value << 5) | (
                0 if c == "="
                else alphabet.index(c))
        raw = value.to_bytes(5, "big")
        take = (8 - group.count("=")) * 5 // 8
        out += raw[:take]
    return bytes(out)


def base32_core(seq, line_size=64,
                alphabet_mode="primary",
                padding_mode="primary",
                line_mode="crlf",
                label_mode="primary",
                container_mode="primary",
                data_mode="wlit"):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    if label_mode == "lower":
        member_name = "identifiers"
    elif label_mode == "longer":
        member_name = "IDENTIFIERS DATA"
    else:
        member_name = "IDENTIFIERS"
    dict_bytes = 0
    if data_mode == "byte8":
        data_bits = 8 * n
        data_bytes = n
        payload = bytes(index[x] % 256 for x in seq)
        byte_pad = 0
    elif data_mode == "utf8":
        payload = "".join(
            str(x) + "\n" for x in seq).encode()
        data_bytes = len(payload)
        data_bits = 8 * data_bytes
        byte_pad = 0
    elif data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
        data_bits = n * wlit
        sym_bytes = (data_bits + 7) // 8
        data_bytes = dict_bytes + sym_bytes
        dictionary = b"".join(
            str(x).encode() + b"\n"
            for x in distinct)
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            sym = (packed << (
                sym_bytes * 8 - data_bits)
                ).to_bytes(sym_bytes, "big") \
                if sym_bytes else b""
        else:
            sym = bytes(sym_bytes)
        payload = dictionary + sym
        byte_pad = sym_bytes * 8 - data_bits
    else:
        data_bits = n * wlit
        data_bytes = (data_bits + 7) // 8
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            payload = (packed << (
                data_bytes * 8 - data_bits)
                ).to_bytes(data_bytes, "big") \
                if data_bytes else b""
        else:
            payload = bytes(data_bytes)
        byte_pad = data_bytes * 8 - data_bits
    eol = b"\r\n" if line_mode == "crlf" else b"\n"
    if container_mode == "crlfs_excluded":
        eol = b""
    if label_mode == "lower":
        header_text = (
            f"-----begin {member_name}-----")
        footer_text = (
            f"-----end {member_name}-----")
    else:
        header_text = (
            f"-----BEGIN {member_name}-----")
        footer_text = (
            f"-----END {member_name}-----")
    header_line = header_text.encode() + eol
    footer_line = footer_text.encode() + eol
    encoded, data_chars, pad_count = \
        _base32_encode(payload, alphabet_mode,
                       padding_mode,
                       container_mode)
    if label_mode == "lower_encoded":
        encoded = encoded.lower()
    if line_size:
        lines = [encoded[i:i + line_size]
                 for i in range(0, len(encoded),
                                line_size)]
    else:
        lines = [encoded] if encoded else []
    num_lines = len(lines)
    no_frame = container_mode in (
        "no_header_footer",
        "header_footer_excluded")
    frame_head = b"" if no_frame else header_line
    frame_tail = b"" if no_frame else footer_line
    body = b"".join(line + eol for line in lines)
    text = frame_head + body + frame_tail
    split = {
        "header": 0 if no_frame else
            8 * len(header_text),
        "header_crlf": 0 if no_frame else
            8 * len(eol),
        "encoded_data_chars": 8 * data_chars,
        "padding_chars": 8 * pad_count,
        "encoded_line_crlfs":
            8 * len(eol) * num_lines,
        "footer": 0 if no_frame else
            8 * len(footer_text),
        "footer_crlf": 0 if no_frame else
            8 * len(eol)}
    total = sum(split.values())
    assert total == 8 * len(text), (total, text)
    if container_mode == "data_only":
        total = data_bits
        split = {k: 0 for k in split}
    payload_bits = data_bits
    header_bits = total - payload_bits
    ok = True
    decoded = []
    if container_mode == "data_only":
        decoded = list(seq) if data_mode != "byte8" \
            or v <= 256 else []
        ok = decoded == seq
    else:
        raw = text
        if not no_frame:
            if not raw.startswith(header_line):
                ok = False
            raw = raw[len(header_line):]
            if not raw.endswith(footer_line):
                ok = False
            raw = raw[:len(raw) - len(footer_line)] \
                if footer_line else raw
        if not eol:
            encoded_back = raw
        else:
            rows = raw.split(eol) if raw else []
            if rows and rows[-1] == b"":
                rows = rows[:-1]
            if len(rows) != num_lines:
                ok = False
            encoded_back = b"".join(rows)
        if encoded_back != encoded:
            ok = False
        payload_back = _base32_decode_encoded(
            encoded_back, alphabet_mode)
        if payload_back is None:
            ok = False
            payload_back = b""
        if payload_back != payload:
            ok = False
        if len(payload_back) != data_bytes:
            ok = False
        fork = payload_back
        if data_mode == "byte8":
            decoded = [distinct[b] if b < v else None
                       for b in fork]
        elif data_mode == "utf8":
            decoded = fork.decode().splitlines() \
                if fork else []
        elif data_mode == "dictionary":
            sym = fork[dict_bytes:]
            if wlit and n:
                packed = int.from_bytes(sym, "big")
                total_sym_bits = len(sym) * 8
                decoded = []
                for t in range(n):
                    shift = total_sym_bits \
                        - wlit * (t + 1)
                    decoded.append(distinct[
                        (packed >> shift)
                        & ((1 << wlit) - 1)])
            else:
                decoded = []
        else:
            if wlit and n:
                packed = int.from_bytes(fork, "big")
                decoded = []
                for t in range(n):
                    shift = data_bytes * 8 \
                        - wlit * (t + 1)
                    decoded.append(distinct[
                        (packed >> shift)
                        & ((1 << wlit) - 1)])
            else:
                decoded = []
        ok = bool(ok and decoded == seq)
    elements = []
    element_bases = []
    cumulative = 0
    for t, x in enumerate(seq):
        charge = wlit if data_mode in (
            "wlit", "dictionary") else 8
        cumulative += charge
        elements.append(
            (t + 1, 0, "literal", t + 1, 1,
             (x, index[x]), charge, cumulative))
        element_bases.append(charge)
    allocated = [0.0] * n
    if n:
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + header_bits / n
            else:
                allocated[t] = (wlit if data_mode in
                                ("wlit", "dictionary")
                                else 8) \
                    + header_bits / n
    counts = Counter()
    counts["entry"] = 1
    counts["literal"] = n
    per_entry = ((0, n, "base32", data_mode, n,
                  8 * len(header_line),
                  8 * data_bytes, byte_pad,
                  data_bytes),)
    header_vals = (
        header_text, member_name, line_size,
        alphabet_mode, line_size, data_bytes,
        num_lines, len(header_line),
        len(encoded), pad_count, byte_pad,
        len(text), data_chars, num_lines,
        len(encoded), len(footer_line),
        len(footer_line), len(text), line_size,
        data_mode, len(header_line), byte_pad)
    header_hex = (
        tuple(member_name.encode()),
        tuple(b"-----BEGIN"),
        tuple(str(line_size).encode()),
        tuple(header_text.encode()),
        tuple(footer_text.encode()),
        tuple(b"-----END"))
    fields = (("header", len(header_line)),
              ("data_bytes", data_bytes),
              ("lines", num_lines),
              ("encoded_chars", len(encoded)),
              ("padding_count", pad_count),
              ("text_bytes", len(text)))
    return {"total": total, "header": header_bits,
            "preamble": header_bits,
            "payload": payload_bits,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": Counter(seq),
            "split": split,
            "chunks": 1,
            "chunk_size": line_size,
            "window": line_size,
            "per_chunk": per_entry,
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits": 8 * data_bytes,
            "packed_bytes": data_bytes,
            "metadata": {"bytes": len(text),
                         "pack": 1,
                         "unpack": 2,
                         "files": 1,
                         "name_bytes":
                             len(member_name)},
            "lit_bits": data_bits,
            "rep_bits": byte_pad,
            "exp_bits": 8 * pad_count,
            "uncomp_bits": 8 * dict_bytes,
            "files": 1,
            "extra_n": 0,
            "archive_blocks": 2,
            "fixed": header_bits,
            "covering_counts": Counter(seq),
            "covered_counts": Counter(),
            "distinct": distinct,
            "check": len(text),
            "check_hex": tuple(
                member_name.encode()),
            "data_bytes": data_bytes,
            "data_padded_bytes":
                data_bytes + pad_count,
            "total_bytes": total // 8
            if container_mode != "data_only"
            else data_bytes,
            "trailer": 0,
            "subtotal_bytes":
                data_bytes + pad_count,
            "archive_pad_bytes": pad_count,
            "archive_block": 2,
            "dict_bytes": dict_bytes,
            "header_vals": header_vals,
            "header_hex": header_hex,
            "trailer_vals": (num_lines,
                             len(encoded),
                             pad_count,
                             data_chars),
            "trailer_hex": (
                tuple(footer_line),
                tuple(member_name.encode())),
            "magic": ("-----BEGIN",),
            "namesize": len(member_name),
            "mode": line_size,
            "header_name_padded": len(header_line),
            "trailer_padded": 0,
            "member_name": member_name,
            "end_magic": (0, len(member_name), 0),
            "fields": fields,
            "decode_ok": ok,
            "covered": len(decoded) if ok else 0,
            "consumed": total if ok else 0,
            "trailing": 0,
            "header_block": len(header_line),
            "main_block": len(header_line),
            "file_block": len(header_line),
            "archive_block_bytes":
                len(header_line) + len(footer_line),
            "dir_offset": len(header_line),
            "dir_length": num_lines,
            "offsets": (len(header_line),),
            "header_bytes": header_line,
            "base32_text": text,
            "base32_data": payload,
            "base32_encoded": encoded}


_B16 = "0123456789ABCDEF"
_B16_LOWER = "0123456789abcdef"


def _base16_encode(payload, alphabet_mode,
                   padding_mode, container_mode):
    pairs = [_B16[b >> 4] + _B16[b & 15]
             for b in payload]
    if alphabet_mode == "lower":
        encoded = "".join(
            p.lower() for p in pairs)
    elif alphabet_mode == "space":
        encoded = " ".join(pairs)
    elif alphabet_mode == "colon":
        encoded = ":".join(pairs)
    elif alphabet_mode == "0x":
        encoded = "".join(
            "0x" + p for p in pairs)
    else:
        encoded = "".join(pairs)
    raw = encoded.encode()
    return raw, len(raw), 0


def _base16_decode_encoded(encoded,
                           alphabet_mode):
    try:
        text = encoded.decode("ascii")
    except Exception:
        return None
    if alphabet_mode in ("space", "colon"):
        sep = " " if alphabet_mode == "space" \
            else ":"
        parts = text.split(sep) if text else []
        if any(len(p) != 2 for p in parts):
            return None
        text = "".join(parts)
    elif alphabet_mode == "0x":
        if len(text) % 4:
            return None
        parts = [text[i:i + 4]
                 for i in range(0, len(text), 4)]
        if any(not p.startswith("0x")
               for p in parts):
            return None
        text = "".join(p[2:] for p in parts)
    alphabet = _B16_LOWER \
        if alphabet_mode == "lower" else _B16
    if len(text) % 2:
        return None
    if any(c not in alphabet for c in text):
        return None
    return bytes(
        int(text[i:i + 2], 16)
        for i in range(0, len(text), 2))


def base16_core(seq, line_size=64,
                alphabet_mode="primary",
                padding_mode="primary",
                line_mode="crlf",
                label_mode="primary",
                container_mode="primary",
                data_mode="wlit"):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    if label_mode == "lower":
        member_name = "identifiers"
    elif label_mode == "longer":
        member_name = "IDENTIFIERS DATA"
    else:
        member_name = "IDENTIFIERS"
    dict_bytes = 0
    if data_mode == "byte8":
        data_bits = 8 * n
        data_bytes = n
        payload = bytes(index[x] % 256 for x in seq)
        byte_pad = 0
    elif data_mode == "utf8":
        payload = "".join(
            str(x) + "\n" for x in seq).encode()
        data_bytes = len(payload)
        data_bits = 8 * data_bytes
        byte_pad = 0
    elif data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
        data_bits = n * wlit
        sym_bytes = (data_bits + 7) // 8
        data_bytes = dict_bytes + sym_bytes
        dictionary = b"".join(
            str(x).encode() + b"\n"
            for x in distinct)
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            sym = (packed << (
                sym_bytes * 8 - data_bits)
                ).to_bytes(sym_bytes, "big") \
                if sym_bytes else b""
        else:
            sym = bytes(sym_bytes)
        payload = dictionary + sym
        byte_pad = sym_bytes * 8 - data_bits
    else:
        data_bits = n * wlit
        data_bytes = (data_bits + 7) // 8
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            payload = (packed << (
                data_bytes * 8 - data_bits)
                ).to_bytes(data_bytes, "big") \
                if data_bytes else b""
        else:
            payload = bytes(data_bytes)
        byte_pad = data_bytes * 8 - data_bits
    eol = b"\r\n" if line_mode == "crlf" else b"\n"
    if container_mode == "crlfs_excluded":
        eol = b""
    if label_mode == "lower":
        header_text = (
            f"-----begin {member_name}-----")
        footer_text = (
            f"-----end {member_name}-----")
    else:
        header_text = (
            f"-----BEGIN {member_name}-----")
        footer_text = (
            f"-----END {member_name}-----")
    header_line = header_text.encode() + eol
    footer_line = footer_text.encode() + eol
    encoded, data_chars, pad_count = \
        _base16_encode(payload, alphabet_mode,
                       padding_mode,
                       container_mode)
    if line_size:
        lines = [encoded[i:i + line_size]
                 for i in range(0, len(encoded),
                                line_size)]
    else:
        lines = [encoded] if encoded else []
    num_lines = len(lines)
    no_frame = container_mode in (
        "no_header_footer",
        "header_footer_excluded")
    frame_head = b"" if no_frame else header_line
    frame_tail = b"" if no_frame else footer_line
    body = b"".join(line + eol for line in lines)
    text = frame_head + body + frame_tail
    split = {
        "header": 0 if no_frame else
            8 * len(header_text),
        "header_crlf": 0 if no_frame else
            8 * len(eol),
        "encoded_data_chars": 8 * data_chars,
        "padding_chars": 8 * pad_count,
        "encoded_line_crlfs":
            8 * len(eol) * num_lines,
        "footer": 0 if no_frame else
            8 * len(footer_text),
        "footer_crlf": 0 if no_frame else
            8 * len(eol)}
    total = sum(split.values())
    assert total == 8 * len(text), (total, text)
    if container_mode == "data_only":
        total = data_bits
        split = {k: 0 for k in split}
    payload_bits = data_bits
    header_bits = total - payload_bits
    ok = True
    decoded = []
    if container_mode == "data_only":
        decoded = list(seq) if data_mode != "byte8" \
            or v <= 256 else []
        ok = decoded == seq
    else:
        raw = text
        if not no_frame:
            if not raw.startswith(header_line):
                ok = False
            raw = raw[len(header_line):]
            if not raw.endswith(footer_line):
                ok = False
            raw = raw[:len(raw) - len(footer_line)] \
                if footer_line else raw
        if not eol:
            encoded_back = raw
        else:
            rows = raw.split(eol) if raw else []
            if rows and rows[-1] == b"":
                rows = rows[:-1]
            if len(rows) != num_lines:
                ok = False
            encoded_back = b"".join(rows)
        if encoded_back != encoded:
            ok = False
        payload_back = _base16_decode_encoded(
            encoded_back, alphabet_mode)
        if payload_back is None:
            ok = False
            payload_back = b""
        if payload_back != payload:
            ok = False
        if len(payload_back) != data_bytes:
            ok = False
        fork = payload_back
        if data_mode == "byte8":
            decoded = [distinct[b] if b < v else None
                       for b in fork]
        elif data_mode == "utf8":
            decoded = fork.decode().splitlines() \
                if fork else []
        elif data_mode == "dictionary":
            sym = fork[dict_bytes:]
            if wlit and n:
                packed = int.from_bytes(sym, "big")
                total_sym_bits = len(sym) * 8
                decoded = []
                for t in range(n):
                    shift = total_sym_bits \
                        - wlit * (t + 1)
                    decoded.append(distinct[
                        (packed >> shift)
                        & ((1 << wlit) - 1)])
            else:
                decoded = []
        else:
            if wlit and n:
                packed = int.from_bytes(fork, "big")
                decoded = []
                for t in range(n):
                    shift = data_bytes * 8 \
                        - wlit * (t + 1)
                    decoded.append(distinct[
                        (packed >> shift)
                        & ((1 << wlit) - 1)])
            else:
                decoded = []
        ok = bool(ok and decoded == seq)
    elements = []
    element_bases = []
    cumulative = 0
    for t, x in enumerate(seq):
        charge = wlit if data_mode in (
            "wlit", "dictionary") else 8
        cumulative += charge
        elements.append(
            (t + 1, 0, "literal", t + 1, 1,
             (x, index[x]), charge, cumulative))
        element_bases.append(charge)
    allocated = [0.0] * n
    if n:
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + header_bits / n
            else:
                allocated[t] = (wlit if data_mode in
                                ("wlit", "dictionary")
                                else 8) \
                    + header_bits / n
    counts = Counter()
    counts["entry"] = 1
    counts["literal"] = n
    per_entry = ((0, n, "base16", data_mode, n,
                  8 * len(header_line),
                  8 * data_bytes, byte_pad,
                  data_bytes),)
    header_vals = (
        header_text, member_name, line_size,
        alphabet_mode, line_size, data_bytes,
        num_lines, len(header_line),
        len(encoded), pad_count, byte_pad,
        len(text), data_chars, num_lines,
        len(encoded), len(footer_line),
        len(footer_line), len(text), line_size,
        data_mode, len(header_line), byte_pad)
    header_hex = (
        tuple(member_name.encode()),
        tuple(b"-----BEGIN"),
        tuple(str(line_size).encode()),
        tuple(header_text.encode()),
        tuple(footer_text.encode()),
        tuple(b"-----END"))
    fields = (("header", len(header_line)),
              ("data_bytes", data_bytes),
              ("lines", num_lines),
              ("encoded_chars", len(encoded)),
              ("padding_count", pad_count),
              ("text_bytes", len(text)))
    return {"total": total, "header": header_bits,
            "preamble": header_bits,
            "payload": payload_bits,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": Counter(seq),
            "split": split,
            "chunks": 1,
            "chunk_size": line_size,
            "window": line_size,
            "per_chunk": per_entry,
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits": 8 * data_bytes,
            "packed_bytes": data_bytes,
            "metadata": {"bytes": len(text),
                         "pack": 1,
                         "unpack": 2,
                         "files": 1,
                         "name_bytes":
                             len(member_name)},
            "lit_bits": data_bits,
            "rep_bits": byte_pad,
            "exp_bits": 8 * pad_count,
            "uncomp_bits": 8 * dict_bytes,
            "files": 1,
            "extra_n": 0,
            "archive_blocks": 2,
            "fixed": header_bits,
            "covering_counts": Counter(seq),
            "covered_counts": Counter(),
            "distinct": distinct,
            "check": len(text),
            "check_hex": tuple(
                member_name.encode()),
            "data_bytes": data_bytes,
            "data_padded_bytes":
                data_bytes + pad_count,
            "total_bytes": total // 8
            if container_mode != "data_only"
            else data_bytes,
            "trailer": 0,
            "subtotal_bytes":
                data_bytes + pad_count,
            "archive_pad_bytes": pad_count,
            "archive_block": 2,
            "dict_bytes": dict_bytes,
            "header_vals": header_vals,
            "header_hex": header_hex,
            "trailer_vals": (num_lines,
                             len(encoded),
                             pad_count,
                             data_chars),
            "trailer_hex": (
                tuple(footer_line),
                tuple(member_name.encode())),
            "magic": ("-----BEGIN",),
            "namesize": len(member_name),
            "mode": line_size,
            "header_name_padded": len(header_line),
            "trailer_padded": 0,
            "member_name": member_name,
            "end_magic": (0, len(member_name), 0),
            "fields": fields,
            "decode_ok": ok,
            "covered": len(decoded) if ok else 0,
            "consumed": total if ok else 0,
            "trailing": 0,
            "header_block": len(header_line),
            "main_block": len(header_line),
            "file_block": len(header_line),
            "archive_block_bytes":
                len(header_line) + len(footer_line),
            "dir_offset": len(header_line),
            "dir_length": num_lines,
            "offsets": (len(header_line),),
            "header_bytes": header_line,
            "base16_text": text,
            "base16_data": payload,
            "base16_encoded": encoded}


def _base85_groups(payload, alphabet_mode):
    groups = []
    for i in range(0, len(payload), 4):
        group = payload[i:i + 4]
        if alphabet_mode == "z" and \
                group == b"\x00\x00\x00\x00":
            groups.append(b"z")
            continue
        value = int.from_bytes(
            group.ljust(4, b"\x00"), "big")
        digits = []
        for _ in range(5):
            digits.append(value % 85)
            value //= 85
        chars = bytes(
            33 + d for d in reversed(digits))
        take = 5 if len(group) == 4 \
            else len(group) + 1
        groups.append(chars[:take])
    return groups


def _base85_encode(payload, alphabet_mode,
                   padding_mode, container_mode):
    groups = _base85_groups(payload, alphabet_mode)
    if alphabet_mode == "space":
        encoded = b" ".join(groups)
    else:
        encoded = b"".join(groups)
    return encoded, len(encoded), 0


def _base85_decode_encoded(encoded,
                           alphabet_mode):
    try:
        text = encoded.decode("ascii")
    except Exception:
        return None
    if alphabet_mode == "space":
        parts = text.split(" ") if text else []
        if any(not p for p in parts):
            return None
        if any(len(p) != 5 for p in parts[:-1]):
            return None
        if parts and not 2 <= len(parts[-1]) <= 5:
            return None
        text = "".join(parts)
    out = bytearray()
    i = 0
    while i < len(text):
        if alphabet_mode == "z" and text[i] == "z":
            out += b"\x00\x00\x00\x00"
            i += 1
            continue
        rem = len(text) - i
        if rem == 1:
            return None
        if rem < 5:
            group = text[i:]
            r = rem - 1
            if any(not "!" <= c <= "u"
                   for c in group):
                return None
            digits = [ord(c) - 33 for c in group]
            digits += [84] * (5 - rem)
            value = 0
            for d in digits:
                value = value * 85 + d
            if value >= 256 ** 4:
                return None
            raw = value.to_bytes(4, "big")[:r]
            if _base85_groups(
                    raw, "primary")[0].decode() \
                    != group:
                return None
            out += raw
            i = len(text)
        else:
            group = text[i:i + 5]
            if any(not "!" <= c <= "u"
                   for c in group):
                return None
            value = 0
            for c in group:
                value = value * 85 + ord(c) - 33
            if value >= 256 ** 4:
                return None
            out += value.to_bytes(4, "big")
            i += 5
    return bytes(out)


def base85_core(seq, line_size=64,
                alphabet_mode="primary",
                padding_mode="primary",
                line_mode="crlf",
                label_mode="primary",
                container_mode="primary",
                data_mode="wlit"):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    if label_mode == "lower":
        member_name = "identifiers"
    elif label_mode == "longer":
        member_name = "IDENTIFIERS DATA"
    else:
        member_name = "IDENTIFIERS"
    dict_bytes = 0
    if data_mode == "byte8":
        data_bits = 8 * n
        data_bytes = n
        payload = bytes(index[x] % 256 for x in seq)
        byte_pad = 0
    elif data_mode == "utf8":
        payload = "".join(
            str(x) + "\n" for x in seq).encode()
        data_bytes = len(payload)
        data_bits = 8 * data_bytes
        byte_pad = 0
    elif data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
        data_bits = n * wlit
        sym_bytes = (data_bits + 7) // 8
        data_bytes = dict_bytes + sym_bytes
        dictionary = b"".join(
            str(x).encode() + b"\n"
            for x in distinct)
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            sym = (packed << (
                sym_bytes * 8 - data_bits)
                ).to_bytes(sym_bytes, "big") \
                if sym_bytes else b""
        else:
            sym = bytes(sym_bytes)
        payload = dictionary + sym
        byte_pad = sym_bytes * 8 - data_bits
    else:
        data_bits = n * wlit
        data_bytes = (data_bits + 7) // 8
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            payload = (packed << (
                data_bytes * 8 - data_bits)
                ).to_bytes(data_bytes, "big") \
                if data_bytes else b""
        else:
            payload = bytes(data_bytes)
        byte_pad = data_bytes * 8 - data_bits
    eol = b"\r\n" if line_mode == "crlf" else b"\n"
    if container_mode == "crlfs_excluded":
        eol = b""
    if label_mode == "lower":
        header_text = (
            f"-----begin {member_name}-----")
        footer_text = (
            f"-----end {member_name}-----")
    else:
        header_text = (
            f"-----BEGIN {member_name}-----")
        footer_text = (
            f"-----END {member_name}-----")
    if alphabet_mode == "adobe":
        header_text = "<~"
        footer_text = "~>"
    header_line = header_text.encode() + eol
    footer_line = footer_text.encode() + eol
    encoded, data_chars, pad_count = \
        _base85_encode(payload, alphabet_mode,
                       padding_mode,
                       container_mode)
    if line_size:
        lines = [encoded[i:i + line_size]
                 for i in range(0, len(encoded),
                                line_size)]
    else:
        lines = [encoded] if encoded else []
    num_lines = len(lines)
    no_frame = container_mode in (
        "no_header_footer",
        "header_footer_excluded")
    frame_head = b"" if no_frame else header_line
    frame_tail = b"" if no_frame else footer_line
    body = b"".join(line + eol for line in lines)
    text = frame_head + body + frame_tail
    split = {
        "header": 0 if no_frame else
            8 * len(header_text),
        "header_crlf": 0 if no_frame else
            8 * len(eol),
        "encoded_data_chars": 8 * data_chars,
        "padding_chars": 8 * pad_count,
        "encoded_line_crlfs":
            8 * len(eol) * num_lines,
        "footer": 0 if no_frame else
            8 * len(footer_text),
        "footer_crlf": 0 if no_frame else
            8 * len(eol)}
    total = sum(split.values())
    assert total == 8 * len(text), (total, text)
    if container_mode == "data_only":
        total = data_bits
        split = {k: 0 for k in split}
    payload_bits = data_bits
    header_bits = total - payload_bits
    ok = True
    decoded = []
    if container_mode == "data_only":
        decoded = list(seq) if data_mode != "byte8" \
            or v <= 256 else []
        ok = decoded == seq
    else:
        raw = text
        if not no_frame:
            if not raw.startswith(header_line):
                ok = False
            raw = raw[len(header_line):]
            if not raw.endswith(footer_line):
                ok = False
            raw = raw[:len(raw) - len(footer_line)] \
                if footer_line else raw
        if not eol:
            encoded_back = raw
        else:
            rows = raw.split(eol) if raw else []
            if rows and rows[-1] == b"":
                rows = rows[:-1]
            if len(rows) != num_lines:
                ok = False
            encoded_back = b"".join(rows)
        if encoded_back != encoded:
            ok = False
        payload_back = _base85_decode_encoded(
            encoded_back, alphabet_mode)
        if payload_back is None:
            ok = False
            payload_back = b""
        if payload_back != payload:
            ok = False
        if len(payload_back) != data_bytes:
            ok = False
        fork = payload_back
        if data_mode == "byte8":
            decoded = [distinct[b] if b < v else None
                       for b in fork]
        elif data_mode == "utf8":
            decoded = fork.decode().splitlines() \
                if fork else []
        elif data_mode == "dictionary":
            sym = fork[dict_bytes:]
            if wlit and n:
                packed = int.from_bytes(sym, "big")
                total_sym_bits = len(sym) * 8
                decoded = []
                for t in range(n):
                    shift = total_sym_bits \
                        - wlit * (t + 1)
                    decoded.append(distinct[
                        (packed >> shift)
                        & ((1 << wlit) - 1)])
            else:
                decoded = []
        else:
            if wlit and n:
                packed = int.from_bytes(fork, "big")
                decoded = []
                for t in range(n):
                    shift = data_bytes * 8 \
                        - wlit * (t + 1)
                    decoded.append(distinct[
                        (packed >> shift)
                        & ((1 << wlit) - 1)])
            else:
                decoded = []
        ok = bool(ok and decoded == seq)
    elements = []
    element_bases = []
    cumulative = 0
    for t, x in enumerate(seq):
        charge = wlit if data_mode in (
            "wlit", "dictionary") else 8
        cumulative += charge
        elements.append(
            (t + 1, 0, "literal", t + 1, 1,
             (x, index[x]), charge, cumulative))
        element_bases.append(charge)
    allocated = [0.0] * n
    if n:
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + header_bits / n
            else:
                allocated[t] = (wlit if data_mode in
                                ("wlit", "dictionary")
                                else 8) \
                    + header_bits / n
    counts = Counter()
    counts["entry"] = 1
    counts["literal"] = n
    per_entry = ((0, n, "base85", data_mode, n,
                  8 * len(header_line),
                  8 * data_bytes, byte_pad,
                  data_bytes),)
    header_vals = (
        header_text, member_name, line_size,
        alphabet_mode, line_size, data_bytes,
        num_lines, len(header_line),
        len(encoded), pad_count, byte_pad,
        len(text), data_chars, num_lines,
        len(encoded), len(footer_line),
        len(footer_line), len(text), line_size,
        data_mode, len(header_line), byte_pad)
    header_hex = (
        tuple(member_name.encode()),
        tuple(b"-----BEGIN"),
        tuple(str(line_size).encode()),
        tuple(header_text.encode()),
        tuple(footer_text.encode()),
        tuple(b"-----END"))
    fields = (("header", len(header_line)),
              ("data_bytes", data_bytes),
              ("lines", num_lines),
              ("encoded_chars", len(encoded)),
              ("padding_count", pad_count),
              ("text_bytes", len(text)))
    return {"total": total, "header": header_bits,
            "preamble": header_bits,
            "payload": payload_bits,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": Counter(seq),
            "split": split,
            "chunks": 1,
            "chunk_size": line_size,
            "window": line_size,
            "per_chunk": per_entry,
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits": 8 * data_bytes,
            "packed_bytes": data_bytes,
            "metadata": {"bytes": len(text),
                         "pack": 1,
                         "unpack": 2,
                         "files": 1,
                         "name_bytes":
                             len(member_name)},
            "lit_bits": data_bits,
            "rep_bits": byte_pad,
            "exp_bits": 8 * pad_count,
            "uncomp_bits": 8 * dict_bytes,
            "files": 1,
            "extra_n": 0,
            "archive_blocks": 2,
            "fixed": header_bits,
            "covering_counts": Counter(seq),
            "covered_counts": Counter(),
            "distinct": distinct,
            "check": len(text),
            "check_hex": tuple(
                member_name.encode()),
            "data_bytes": data_bytes,
            "data_padded_bytes":
                data_bytes + pad_count,
            "total_bytes": total // 8
            if container_mode != "data_only"
            else data_bytes,
            "trailer": 0,
            "subtotal_bytes":
                data_bytes + pad_count,
            "archive_pad_bytes": pad_count,
            "archive_block": 2,
            "dict_bytes": dict_bytes,
            "header_vals": header_vals,
            "header_hex": header_hex,
            "trailer_vals": (num_lines,
                             len(encoded),
                             pad_count,
                             data_chars),
            "trailer_hex": (
                tuple(footer_line),
                tuple(member_name.encode())),
            "magic": ("-----BEGIN",),
            "namesize": len(member_name),
            "mode": line_size,
            "header_name_padded": len(header_line),
            "trailer_padded": 0,
            "member_name": member_name,
            "end_magic": (0, len(member_name), 0),
            "fields": fields,
            "decode_ok": ok,
            "covered": len(decoded) if ok else 0,
            "consumed": total if ok else 0,
            "trailing": 0,
            "header_block": len(header_line),
            "main_block": len(header_line),
            "file_block": len(header_line),
            "archive_block_bytes":
                len(header_line) + len(footer_line),
            "dir_offset": len(header_line),
            "dir_length": num_lines,
            "offsets": (len(header_line),),
            "header_bytes": header_line,
            "base85_text": text,
            "base85_data": payload,
            "base85_encoded": encoded}


_B58_BTC = ("123456789ABCDEFGHJKLMNPQRSTUVWXYZ"
            "abcdefghijkmnopqrstuvwxyz")
_B58_FLICKR = ("123456789abcdefghijkmnopqrstuvwxyz"
               "ABCDEFGHJKLMNPQRSTUVWXYZ")
_B58_RIPPLE = ("rpshnaf39wBUDNEGHJKLM4PQRST7VWXYZ2bcde"
               "Cg65jkm8oFqi1tuvAxyz")


def _base58_alphabet(alphabet_mode):
    if alphabet_mode == "flickr":
        return _B58_FLICKR
    if alphabet_mode == "ripple":
        return _B58_RIPPLE
    return _B58_BTC


def _base58_encode(payload, alphabet_mode,
                   padding_mode, container_mode):
    alpha = _base58_alphabet(alphabet_mode)
    data = payload
    if alphabet_mode == "check":
        digest = hashlib.sha256(
            hashlib.sha256(payload).digest()
            ).digest()
        data = payload + digest[:4]
    zeros = 0
    while zeros < len(data) and \
            data[zeros] == 0:
        zeros += 1
    value = int.from_bytes(data, "big")
    digits = []
    while value:
        value, rem = divmod(value, 58)
        digits.append(alpha[rem])
    significant = "".join(reversed(digits))
    encoded = alpha[0] * zeros + significant
    if alphabet_mode == "space":
        groups = [encoded[i:i + 8] for i in
                  range(0, len(encoded), 8)]
        encoded = " ".join(groups)
    raw = encoded.encode()
    return raw, len(raw) - zeros, zeros


def _base58_decode_encoded(encoded,
                           alphabet_mode):
    try:
        text = encoded.decode("ascii")
    except Exception:
        return None
    if alphabet_mode == "space":
        parts = text.split(" ") if text else []
        if any(not p for p in parts):
            return None
        if any(len(p) != 8 for p in parts[:-1]):
            return None
        if parts and not 1 <= len(parts[-1]) <= 8:
            return None
        text = "".join(parts)
    alpha = _base58_alphabet(alphabet_mode)
    if any(c not in alpha for c in text):
        return None
    zeros = len(text) - len(text.lstrip(alpha[0]))
    value = 0
    for c in text:
        value = value * 58 + alpha.index(c)
    if value:
        body = value.to_bytes(
            (value.bit_length() + 7) // 8, "big")
    else:
        body = b""
    raw = b"\x00" * zeros + body
    if alphabet_mode == "check":
        if len(raw) < 4:
            return None
        payload, check = raw[:-4], raw[-4:]
        digest = hashlib.sha256(
            hashlib.sha256(payload).digest()
            ).digest()
        if check != digest[:4]:
            return None
        return payload
    return raw


def base58_core(seq, line_size=64,
                alphabet_mode="primary",
                padding_mode="primary",
                line_mode="crlf",
                label_mode="primary",
                container_mode="primary",
                data_mode="wlit"):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    if label_mode == "lower":
        member_name = "identifiers"
    elif label_mode == "longer":
        member_name = "IDENTIFIERS DATA"
    else:
        member_name = "IDENTIFIERS"
    dict_bytes = 0
    if data_mode == "byte8":
        data_bits = 8 * n
        data_bytes = n
        payload = bytes(index[x] % 256 for x in seq)
        byte_pad = 0
    elif data_mode == "utf8":
        payload = "".join(
            str(x) + "\n" for x in seq).encode()
        data_bytes = len(payload)
        data_bits = 8 * data_bytes
        byte_pad = 0
    elif data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
        data_bits = n * wlit
        sym_bytes = (data_bits + 7) // 8
        data_bytes = dict_bytes + sym_bytes
        dictionary = b"".join(
            str(x).encode() + b"\n"
            for x in distinct)
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            sym = (packed << (
                sym_bytes * 8 - data_bits)
                ).to_bytes(sym_bytes, "big") \
                if sym_bytes else b""
        else:
            sym = bytes(sym_bytes)
        payload = dictionary + sym
        byte_pad = sym_bytes * 8 - data_bits
    else:
        data_bits = n * wlit
        data_bytes = (data_bits + 7) // 8
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            payload = (packed << (
                data_bytes * 8 - data_bits)
                ).to_bytes(data_bytes, "big") \
                if data_bytes else b""
        else:
            payload = bytes(data_bytes)
        byte_pad = data_bytes * 8 - data_bits
    eol = b"\r\n" if line_mode == "crlf" else b"\n"
    if container_mode == "crlfs_excluded":
        eol = b""
    if label_mode == "lower":
        header_text = (
            f"-----begin {member_name}-----")
        footer_text = (
            f"-----end {member_name}-----")
    else:
        header_text = (
            f"-----BEGIN {member_name}-----")
        footer_text = (
            f"-----END {member_name}-----")
    header_line = header_text.encode() + eol
    footer_line = footer_text.encode() + eol
    encoded, data_chars, pad_count = \
        _base58_encode(payload, alphabet_mode,
                       padding_mode,
                       container_mode)
    if line_size:
        lines = [encoded[i:i + line_size]
                 for i in range(0, len(encoded),
                                line_size)]
    else:
        lines = [encoded] if encoded else []
    num_lines = len(lines)
    no_frame = container_mode in (
        "no_header_footer",
        "header_footer_excluded")
    frame_head = b"" if no_frame else header_line
    frame_tail = b"" if no_frame else footer_line
    body = b"".join(line + eol for line in lines)
    text = frame_head + body + frame_tail
    split = {
        "header": 0 if no_frame else
            8 * len(header_text),
        "header_crlf": 0 if no_frame else
            8 * len(eol),
        "encoded_data_chars": 8 * data_chars,
        "padding_chars": 8 * pad_count,
        "encoded_line_crlfs":
            8 * len(eol) * num_lines,
        "footer": 0 if no_frame else
            8 * len(footer_text),
        "footer_crlf": 0 if no_frame else
            8 * len(eol)}
    total = sum(split.values())
    assert total == 8 * len(text), (total, text)
    if container_mode == "data_only":
        total = data_bits
        split = {k: 0 for k in split}
    payload_bits = data_bits
    header_bits = total - payload_bits
    ok = True
    decoded = []
    if container_mode == "data_only":
        decoded = list(seq) if data_mode != "byte8" \
            or v <= 256 else []
        ok = decoded == seq
    else:
        raw = text
        if not no_frame:
            if not raw.startswith(header_line):
                ok = False
            raw = raw[len(header_line):]
            if not raw.endswith(footer_line):
                ok = False
            raw = raw[:len(raw) - len(footer_line)] \
                if footer_line else raw
        if not eol:
            encoded_back = raw
        else:
            rows = raw.split(eol) if raw else []
            if rows and rows[-1] == b"":
                rows = rows[:-1]
            if len(rows) != num_lines:
                ok = False
            encoded_back = b"".join(rows)
        if encoded_back != encoded:
            ok = False
        payload_back = _base58_decode_encoded(
            encoded_back, alphabet_mode)
        if payload_back is None:
            ok = False
            payload_back = b""
        if payload_back != payload:
            ok = False
        if len(payload_back) != data_bytes:
            ok = False
        fork = payload_back
        if data_mode == "byte8":
            decoded = [distinct[b] if b < v else None
                       for b in fork]
        elif data_mode == "utf8":
            decoded = fork.decode().splitlines() \
                if fork else []
        elif data_mode == "dictionary":
            sym = fork[dict_bytes:]
            if wlit and n:
                packed = int.from_bytes(sym, "big")
                total_sym_bits = len(sym) * 8
                decoded = []
                for t in range(n):
                    shift = total_sym_bits \
                        - wlit * (t + 1)
                    decoded.append(distinct[
                        (packed >> shift)
                        & ((1 << wlit) - 1)])
            else:
                decoded = []
        else:
            if wlit and n:
                packed = int.from_bytes(fork, "big")
                decoded = []
                for t in range(n):
                    shift = data_bytes * 8 \
                        - wlit * (t + 1)
                    decoded.append(distinct[
                        (packed >> shift)
                        & ((1 << wlit) - 1)])
            else:
                decoded = []
        ok = bool(ok and decoded == seq)
    elements = []
    element_bases = []
    cumulative = 0
    for t, x in enumerate(seq):
        charge = wlit if data_mode in (
            "wlit", "dictionary") else 8
        cumulative += charge
        elements.append(
            (t + 1, 0, "literal", t + 1, 1,
             (x, index[x]), charge, cumulative))
        element_bases.append(charge)
    allocated = [0.0] * n
    if n:
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + header_bits / n
            else:
                allocated[t] = (wlit if data_mode in
                                ("wlit", "dictionary")
                                else 8) \
                    + header_bits / n
    counts = Counter()
    counts["entry"] = 1
    counts["literal"] = n
    per_entry = ((0, n, "base58", data_mode, n,
                  8 * len(header_line),
                  8 * data_bytes, byte_pad,
                  data_bytes),)
    header_vals = (
        header_text, member_name, line_size,
        alphabet_mode, line_size, data_bytes,
        num_lines, len(header_line),
        len(encoded), pad_count, byte_pad,
        len(text), data_chars, num_lines,
        len(encoded), len(footer_line),
        len(footer_line), len(text), line_size,
        data_mode, len(header_line), byte_pad)
    header_hex = (
        tuple(member_name.encode()),
        tuple(b"-----BEGIN"),
        tuple(str(line_size).encode()),
        tuple(header_text.encode()),
        tuple(footer_text.encode()),
        tuple(b"-----END"))
    fields = (("header", len(header_line)),
              ("data_bytes", data_bytes),
              ("lines", num_lines),
              ("encoded_chars", len(encoded)),
              ("padding_count", pad_count),
              ("text_bytes", len(text)))
    return {"total": total, "header": header_bits,
            "preamble": header_bits,
            "payload": payload_bits,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": Counter(seq),
            "split": split,
            "chunks": 1,
            "chunk_size": line_size,
            "window": line_size,
            "per_chunk": per_entry,
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits": 8 * data_bytes,
            "packed_bytes": data_bytes,
            "metadata": {"bytes": len(text),
                         "pack": 1,
                         "unpack": 2,
                         "files": 1,
                         "name_bytes":
                             len(member_name)},
            "lit_bits": data_bits,
            "rep_bits": byte_pad,
            "exp_bits": 8 * pad_count,
            "uncomp_bits": 8 * dict_bytes,
            "files": 1,
            "extra_n": 0,
            "archive_blocks": 2,
            "fixed": header_bits,
            "covering_counts": Counter(seq),
            "covered_counts": Counter(),
            "distinct": distinct,
            "check": len(text),
            "check_hex": tuple(
                member_name.encode()),
            "data_bytes": data_bytes,
            "data_padded_bytes":
                data_bytes + pad_count,
            "total_bytes": total // 8
            if container_mode != "data_only"
            else data_bytes,
            "trailer": 0,
            "subtotal_bytes":
                data_bytes + pad_count,
            "archive_pad_bytes": pad_count,
            "archive_block": 2,
            "dict_bytes": dict_bytes,
            "header_vals": header_vals,
            "header_hex": header_hex,
            "trailer_vals": (num_lines,
                             len(encoded),
                             pad_count,
                             data_chars),
            "trailer_hex": (
                tuple(footer_line),
                tuple(member_name.encode())),
            "magic": ("-----BEGIN",),
            "namesize": len(member_name),
            "mode": line_size,
            "header_name_padded": len(header_line),
            "trailer_padded": 0,
            "member_name": member_name,
            "end_magic": (0, len(member_name), 0),
            "fields": fields,
            "decode_ok": ok,
            "covered": len(decoded) if ok else 0,
            "consumed": total if ok else 0,
            "trailing": 0,
            "header_block": len(header_line),
            "main_block": len(header_line),
            "file_block": len(header_line),
            "archive_block_bytes":
                len(header_line) + len(footer_line),
            "dir_offset": len(header_line),
            "dir_length": num_lines,
            "offsets": (len(header_line),),
            "header_bytes": header_line,
            "base58_text": text,
            "base58_data": payload,
            "base58_encoded": encoded}


_B62_PRIMARY = ("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
                "abcdefghijklmnopqrstuvwxyz")
_B62_UPPER = ("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
              "abcdefghijklmnopqrstuvwxyz0123456789")
_B62_LOWER = ("abcdefghijklmnopqrstuvwxyz"
              "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789")


def _base62_alphabet(alphabet_mode):
    if alphabet_mode == "upper":
        return _B62_UPPER
    if alphabet_mode == "lower":
        return _B62_LOWER
    return _B62_PRIMARY


def _base62_encode(payload, alphabet_mode,
                   padding_mode, container_mode):
    alpha = _base62_alphabet(alphabet_mode)
    data = payload
    if alphabet_mode == "check":
        digest = hashlib.sha256(
            hashlib.sha256(payload).digest()
            ).digest()
        data = payload + digest[:4]
    zeros = 0
    while zeros < len(data) and \
            data[zeros] == 0:
        zeros += 1
    value = int.from_bytes(data, "big")
    digits = []
    while value:
        value, rem = divmod(value, 62)
        digits.append(alpha[rem])
    significant = "".join(reversed(digits))
    encoded = alpha[0] * zeros + significant
    if alphabet_mode == "space":
        groups = [encoded[i:i + 8] for i in
                  range(0, len(encoded), 8)]
        encoded = " ".join(groups)
    raw = encoded.encode()
    return raw, len(raw) - zeros, zeros


def _base62_decode_encoded(encoded,
                           alphabet_mode):
    try:
        text = encoded.decode("ascii")
    except Exception:
        return None
    if alphabet_mode == "space":
        parts = text.split(" ") if text else []
        if any(not p for p in parts):
            return None
        if any(len(p) != 8 for p in parts[:-1]):
            return None
        if parts and not 1 <= len(parts[-1]) <= 8:
            return None
        text = "".join(parts)
    alpha = _base62_alphabet(alphabet_mode)
    if any(c not in alpha for c in text):
        return None
    zeros = len(text) - len(text.lstrip(alpha[0]))
    value = 0
    for c in text:
        value = value * 62 + alpha.index(c)
    if value:
        body = value.to_bytes(
            (value.bit_length() + 7) // 8, "big")
    else:
        body = b""
    raw = b"\x00" * zeros + body
    if alphabet_mode == "check":
        if len(raw) < 4:
            return None
        payload, check = raw[:-4], raw[-4:]
        digest = hashlib.sha256(
            hashlib.sha256(payload).digest()
            ).digest()
        if check != digest[:4]:
            return None
        return payload
    return raw


def base62_core(seq, line_size=64,
                alphabet_mode="primary",
                padding_mode="primary",
                line_mode="crlf",
                label_mode="primary",
                container_mode="primary",
                data_mode="wlit"):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    if label_mode == "lower":
        member_name = "identifiers"
    elif label_mode == "longer":
        member_name = "IDENTIFIERS DATA"
    else:
        member_name = "IDENTIFIERS"
    dict_bytes = 0
    if data_mode == "byte8":
        data_bits = 8 * n
        data_bytes = n
        payload = bytes(index[x] % 256 for x in seq)
        byte_pad = 0
    elif data_mode == "utf8":
        payload = "".join(
            str(x) + "\n" for x in seq).encode()
        data_bytes = len(payload)
        data_bits = 8 * data_bytes
        byte_pad = 0
    elif data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
        data_bits = n * wlit
        sym_bytes = (data_bits + 7) // 8
        data_bytes = dict_bytes + sym_bytes
        dictionary = b"".join(
            str(x).encode() + b"\n"
            for x in distinct)
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            sym = (packed << (
                sym_bytes * 8 - data_bits)
                ).to_bytes(sym_bytes, "big") \
                if sym_bytes else b""
        else:
            sym = bytes(sym_bytes)
        payload = dictionary + sym
        byte_pad = sym_bytes * 8 - data_bits
    else:
        data_bits = n * wlit
        data_bytes = (data_bits + 7) // 8
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            payload = (packed << (
                data_bytes * 8 - data_bits)
                ).to_bytes(data_bytes, "big") \
                if data_bytes else b""
        else:
            payload = bytes(data_bytes)
        byte_pad = data_bytes * 8 - data_bits
    eol = b"\r\n" if line_mode == "crlf" else b"\n"
    if container_mode == "crlfs_excluded":
        eol = b""
    if label_mode == "lower":
        header_text = (
            f"-----begin {member_name}-----")
        footer_text = (
            f"-----end {member_name}-----")
    else:
        header_text = (
            f"-----BEGIN {member_name}-----")
        footer_text = (
            f"-----END {member_name}-----")
    header_line = header_text.encode() + eol
    footer_line = footer_text.encode() + eol
    encoded, data_chars, pad_count = \
        _base62_encode(payload, alphabet_mode,
                       padding_mode,
                       container_mode)
    if line_size:
        lines = [encoded[i:i + line_size]
                 for i in range(0, len(encoded),
                                line_size)]
    else:
        lines = [encoded] if encoded else []
    num_lines = len(lines)
    no_frame = container_mode in (
        "no_header_footer",
        "header_footer_excluded")
    frame_head = b"" if no_frame else header_line
    frame_tail = b"" if no_frame else footer_line
    body = b"".join(line + eol for line in lines)
    text = frame_head + body + frame_tail
    split = {
        "header": 0 if no_frame else
            8 * len(header_text),
        "header_crlf": 0 if no_frame else
            8 * len(eol),
        "encoded_data_chars": 8 * data_chars,
        "padding_chars": 8 * pad_count,
        "encoded_line_crlfs":
            8 * len(eol) * num_lines,
        "footer": 0 if no_frame else
            8 * len(footer_text),
        "footer_crlf": 0 if no_frame else
            8 * len(eol)}
    total = sum(split.values())
    assert total == 8 * len(text), (total, text)
    if container_mode == "data_only":
        total = data_bits
        split = {k: 0 for k in split}
    payload_bits = data_bits
    header_bits = total - payload_bits
    ok = True
    decoded = []
    if container_mode == "data_only":
        decoded = list(seq) if data_mode != "byte8" \
            or v <= 256 else []
        ok = decoded == seq
    else:
        raw = text
        if not no_frame:
            if not raw.startswith(header_line):
                ok = False
            raw = raw[len(header_line):]
            if not raw.endswith(footer_line):
                ok = False
            raw = raw[:len(raw) - len(footer_line)] \
                if footer_line else raw
        if not eol:
            encoded_back = raw
        else:
            rows = raw.split(eol) if raw else []
            if rows and rows[-1] == b"":
                rows = rows[:-1]
            if len(rows) != num_lines:
                ok = False
            encoded_back = b"".join(rows)
        if encoded_back != encoded:
            ok = False
        payload_back = _base62_decode_encoded(
            encoded_back, alphabet_mode)
        if payload_back is None:
            ok = False
            payload_back = b""
        if payload_back != payload:
            ok = False
        if len(payload_back) != data_bytes:
            ok = False
        fork = payload_back
        if data_mode == "byte8":
            decoded = [distinct[b] if b < v else None
                       for b in fork]
        elif data_mode == "utf8":
            decoded = fork.decode().splitlines() \
                if fork else []
        elif data_mode == "dictionary":
            sym = fork[dict_bytes:]
            if wlit and n:
                packed = int.from_bytes(sym, "big")
                total_sym_bits = len(sym) * 8
                decoded = []
                for t in range(n):
                    shift = total_sym_bits \
                        - wlit * (t + 1)
                    decoded.append(distinct[
                        (packed >> shift)
                        & ((1 << wlit) - 1)])
            else:
                decoded = []
        else:
            if wlit and n:
                packed = int.from_bytes(fork, "big")
                decoded = []
                for t in range(n):
                    shift = data_bytes * 8 \
                        - wlit * (t + 1)
                    decoded.append(distinct[
                        (packed >> shift)
                        & ((1 << wlit) - 1)])
            else:
                decoded = []
        ok = bool(ok and decoded == seq)
    elements = []
    element_bases = []
    cumulative = 0
    for t, x in enumerate(seq):
        charge = wlit if data_mode in (
            "wlit", "dictionary") else 8
        cumulative += charge
        elements.append(
            (t + 1, 0, "literal", t + 1, 1,
             (x, index[x]), charge, cumulative))
        element_bases.append(charge)
    allocated = [0.0] * n
    if n:
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + header_bits / n
            else:
                allocated[t] = (wlit if data_mode in
                                ("wlit", "dictionary")
                                else 8) \
                    + header_bits / n
    counts = Counter()
    counts["entry"] = 1
    counts["literal"] = n
    per_entry = ((0, n, "base62", data_mode, n,
                  8 * len(header_line),
                  8 * data_bytes, byte_pad,
                  data_bytes),)
    header_vals = (
        header_text, member_name, line_size,
        alphabet_mode, line_size, data_bytes,
        num_lines, len(header_line),
        len(encoded), pad_count, byte_pad,
        len(text), data_chars, num_lines,
        len(encoded), len(footer_line),
        len(footer_line), len(text), line_size,
        data_mode, len(header_line), byte_pad)
    header_hex = (
        tuple(member_name.encode()),
        tuple(b"-----BEGIN"),
        tuple(str(line_size).encode()),
        tuple(header_text.encode()),
        tuple(footer_text.encode()),
        tuple(b"-----END"))
    fields = (("header", len(header_line)),
              ("data_bytes", data_bytes),
              ("lines", num_lines),
              ("encoded_chars", len(encoded)),
              ("padding_count", pad_count),
              ("text_bytes", len(text)))
    return {"total": total, "header": header_bits,
            "preamble": header_bits,
            "payload": payload_bits,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": Counter(seq),
            "split": split,
            "chunks": 1,
            "chunk_size": line_size,
            "window": line_size,
            "per_chunk": per_entry,
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits": 8 * data_bytes,
            "packed_bytes": data_bytes,
            "metadata": {"bytes": len(text),
                         "pack": 1,
                         "unpack": 2,
                         "files": 1,
                         "name_bytes":
                             len(member_name)},
            "lit_bits": data_bits,
            "rep_bits": byte_pad,
            "exp_bits": 8 * pad_count,
            "uncomp_bits": 8 * dict_bytes,
            "files": 1,
            "extra_n": 0,
            "archive_blocks": 2,
            "fixed": header_bits,
            "covering_counts": Counter(seq),
            "covered_counts": Counter(),
            "distinct": distinct,
            "check": len(text),
            "check_hex": tuple(
                member_name.encode()),
            "data_bytes": data_bytes,
            "data_padded_bytes":
                data_bytes + pad_count,
            "total_bytes": total // 8
            if container_mode != "data_only"
            else data_bytes,
            "trailer": 0,
            "subtotal_bytes":
                data_bytes + pad_count,
            "archive_pad_bytes": pad_count,
            "archive_block": 2,
            "dict_bytes": dict_bytes,
            "header_vals": header_vals,
            "header_hex": header_hex,
            "trailer_vals": (num_lines,
                             len(encoded),
                             pad_count,
                             data_chars),
            "trailer_hex": (
                tuple(footer_line),
                tuple(member_name.encode())),
            "magic": ("-----BEGIN",),
            "namesize": len(member_name),
            "mode": line_size,
            "header_name_padded": len(header_line),
            "trailer_padded": 0,
            "member_name": member_name,
            "end_magic": (0, len(member_name), 0),
            "fields": fields,
            "decode_ok": ok,
            "covered": len(decoded) if ok else 0,
            "consumed": total if ok else 0,
            "trailing": 0,
            "header_block": len(header_line),
            "main_block": len(header_line),
            "file_block": len(header_line),
            "archive_block_bytes":
                len(header_line) + len(footer_line),
            "dir_offset": len(header_line),
            "dir_length": num_lines,
            "offsets": (len(header_line),),
            "header_bytes": header_line,
            "base62_text": text,
            "base62_data": payload,
            "base62_encoded": encoded}


_B45_ALPHA = ("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
              " $%*+-./:")


def _base45_encode(payload, alphabet_mode,
                   padding_mode, container_mode):
    data = payload
    if alphabet_mode == "check":
        digest = hashlib.sha256(
            hashlib.sha256(payload).digest()
            ).digest()
        data = payload + digest[:4]
    chars = []
    i = 0
    while i + 1 < len(data):
        value = data[i] * 256 + data[i + 1]
        digits = [value % 45,
                  (value // 45) % 45,
                  value // 2025]
        if alphabet_mode == "msf":
            digits.reverse()
        chars.extend(_B45_ALPHA[d]
                     for d in digits)
        i += 2
    full_chars = len(chars)
    single_chars = 0
    if i < len(data):
        digits = [data[i] % 45, data[i] // 45]
        if alphabet_mode == "msf":
            digits.reverse()
        chars.extend(_B45_ALPHA[d]
                     for d in digits)
        single_chars = 2
    encoded = "".join(chars)
    if alphabet_mode == "space":
        groups = [encoded[j:j + 8] for j in
                  range(0, len(encoded), 8)]
        encoded = " ".join(groups)
        if groups:
            full_chars += len(groups) - 1
    raw = encoded.encode()
    return raw, full_chars, single_chars


def _base45_decode_encoded(encoded,
                           alphabet_mode):
    try:
        text = encoded.decode("ascii")
    except Exception:
        return None
    if alphabet_mode == "space":
        # Separators sit after each 8-char group;
        # remove positionally (alphabet has space).
        out = []
        pos = 0
        while pos < len(text):
            group = text[pos:pos + 8]
            if not group:
                return None
            out.append(group)
            pos += len(group)
            if pos < len(text):
                if text[pos] != " ":
                    return None
                pos += 1
                if pos >= len(text):
                    return None
        if any(len(g) != 8 for g in out[:-1]):
            return None
        text = "".join(out)
    if any(c not in _B45_ALPHA for c in text):
        return None
    if len(text) % 3 == 1:
        return None
    idx = [_B45_ALPHA.index(c) for c in text]
    raw = bytearray()
    full_end = len(idx) - (2 if len(idx) % 3
                           == 2 else 0)
    for j in range(0, full_end, 3):
        c0, c1, c2 = idx[j:j + 3]
        if alphabet_mode == "msf":
            value = c0 * 2025 + c1 * 45 + c2
        else:
            value = c0 + 45 * c1 + 2025 * c2
        if value > 65535:
            return None
        raw.append(value // 256)
        raw.append(value % 256)
    if len(idx) % 3 == 2:
        c0, c1 = idx[-2], idx[-1]
        if alphabet_mode == "msf":
            value = c0 * 45 + c1
        else:
            value = c0 + 45 * c1
        if value > 255:
            return None
        raw.append(value)
    raw = bytes(raw)
    if alphabet_mode == "check":
        if len(raw) < 4:
            return None
        payload, check = raw[:-4], raw[-4:]
        digest = hashlib.sha256(
            hashlib.sha256(payload).digest()
            ).digest()
        if check != digest[:4]:
            return None
        return payload
    return raw


def base45_core(seq, line_size=64,
                alphabet_mode="primary",
                padding_mode="primary",
                line_mode="crlf",
                label_mode="primary",
                container_mode="primary",
                data_mode="wlit"):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    if label_mode == "lower":
        member_name = "identifiers"
    elif label_mode == "longer":
        member_name = "IDENTIFIERS DATA"
    else:
        member_name = "IDENTIFIERS"
    dict_bytes = 0
    if data_mode == "byte8":
        data_bits = 8 * n
        data_bytes = n
        payload = bytes(index[x] % 256 for x in seq)
        byte_pad = 0
    elif data_mode == "utf8":
        payload = "".join(
            str(x) + "\n" for x in seq).encode()
        data_bytes = len(payload)
        data_bits = 8 * data_bytes
        byte_pad = 0
    elif data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
        data_bits = n * wlit
        sym_bytes = (data_bits + 7) // 8
        data_bytes = dict_bytes + sym_bytes
        dictionary = b"".join(
            str(x).encode() + b"\n"
            for x in distinct)
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            sym = (packed << (
                sym_bytes * 8 - data_bits)
                ).to_bytes(sym_bytes, "big") \
                if sym_bytes else b""
        else:
            sym = bytes(sym_bytes)
        payload = dictionary + sym
        byte_pad = sym_bytes * 8 - data_bits
    else:
        data_bits = n * wlit
        data_bytes = (data_bits + 7) // 8
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            payload = (packed << (
                data_bytes * 8 - data_bits)
                ).to_bytes(data_bytes, "big") \
                if data_bytes else b""
        else:
            payload = bytes(data_bytes)
        byte_pad = data_bytes * 8 - data_bits
    eol = b"\r\n" if line_mode == "crlf" else b"\n"
    if container_mode == "crlfs_excluded":
        eol = b""
    if label_mode == "lower":
        header_text = (
            f"-----begin {member_name}-----")
        footer_text = (
            f"-----end {member_name}-----")
    else:
        header_text = (
            f"-----BEGIN {member_name}-----")
        footer_text = (
            f"-----END {member_name}-----")
    header_line = header_text.encode() + eol
    footer_line = footer_text.encode() + eol
    encoded, data_chars, pad_count = \
        _base45_encode(payload, alphabet_mode,
                       padding_mode,
                       container_mode)
    if line_size:
        lines = [encoded[i:i + line_size]
                 for i in range(0, len(encoded),
                                line_size)]
    else:
        lines = [encoded] if encoded else []
    num_lines = len(lines)
    no_frame = container_mode in (
        "no_header_footer",
        "header_footer_excluded")
    frame_head = b"" if no_frame else header_line
    frame_tail = b"" if no_frame else footer_line
    body = b"".join(line + eol for line in lines)
    text = frame_head + body + frame_tail
    split = {
        "header": 0 if no_frame else
            8 * len(header_text),
        "header_crlf": 0 if no_frame else
            8 * len(eol),
        "full_pair_chars": 8 * data_chars,
        "final_single_byte_chars":
            8 * pad_count,
        "encoded_line_crlfs":
            8 * len(eol) * num_lines,
        "footer": 0 if no_frame else
            8 * len(footer_text),
        "footer_crlf": 0 if no_frame else
            8 * len(eol)}
    total = sum(split.values())
    assert total == 8 * len(text), (total, text)
    if container_mode == "data_only":
        total = data_bits
        split = {k: 0 for k in split}
    payload_bits = data_bits
    header_bits = total - payload_bits
    ok = True
    decoded = []
    if container_mode == "data_only":
        decoded = list(seq) if data_mode != "byte8" \
            or v <= 256 else []
        ok = decoded == seq
    else:
        raw = text
        if not no_frame:
            if not raw.startswith(header_line):
                ok = False
            raw = raw[len(header_line):]
            if not raw.endswith(footer_line):
                ok = False
            raw = raw[:len(raw) - len(footer_line)] \
                if footer_line else raw
        if not eol:
            encoded_back = raw
        else:
            rows = raw.split(eol) if raw else []
            if rows and rows[-1] == b"":
                rows = rows[:-1]
            if len(rows) != num_lines:
                ok = False
            encoded_back = b"".join(rows)
        if encoded_back != encoded:
            ok = False
        payload_back = _base45_decode_encoded(
            encoded_back, alphabet_mode)
        if payload_back is None:
            ok = False
            payload_back = b""
        if payload_back != payload:
            ok = False
        if len(payload_back) != data_bytes:
            ok = False
        fork = payload_back
        if data_mode == "byte8":
            decoded = [distinct[b] if b < v else None
                       for b in fork]
        elif data_mode == "utf8":
            decoded = fork.decode().splitlines() \
                if fork else []
        elif data_mode == "dictionary":
            sym = fork[dict_bytes:]
            if wlit and n:
                packed = int.from_bytes(sym, "big")
                total_sym_bits = len(sym) * 8
                decoded = []
                for t in range(n):
                    shift = total_sym_bits \
                        - wlit * (t + 1)
                    decoded.append(distinct[
                        (packed >> shift)
                        & ((1 << wlit) - 1)])
            else:
                decoded = []
        else:
            if wlit and n:
                packed = int.from_bytes(fork, "big")
                decoded = []
                for t in range(n):
                    shift = data_bytes * 8 \
                        - wlit * (t + 1)
                    decoded.append(distinct[
                        (packed >> shift)
                        & ((1 << wlit) - 1)])
            else:
                decoded = []
        ok = bool(ok and decoded == seq)
    elements = []
    element_bases = []
    cumulative = 0
    for t, x in enumerate(seq):
        charge = wlit if data_mode in (
            "wlit", "dictionary") else 8
        cumulative += charge
        elements.append(
            (t + 1, 0, "literal", t + 1, 1,
             (x, index[x]), charge, cumulative))
        element_bases.append(charge)
    allocated = [0.0] * n
    if n:
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + header_bits / n
            else:
                allocated[t] = (wlit if data_mode in
                                ("wlit", "dictionary")
                                else 8) \
                    + header_bits / n
    counts = Counter()
    counts["entry"] = 1
    counts["literal"] = n
    per_entry = ((0, n, "base45", data_mode, n,
                  8 * len(header_line),
                  8 * data_bytes, byte_pad,
                  data_bytes),)
    header_vals = (
        header_text, member_name, line_size,
        alphabet_mode, line_size, data_bytes,
        num_lines, len(header_line),
        len(encoded), pad_count, byte_pad,
        len(text), data_chars, num_lines,
        encoded.count(b" "), len(footer_line),
        len(footer_line), len(text), line_size,
        data_mode, len(header_line), byte_pad)
    header_hex = (
        tuple(member_name.encode()),
        tuple(b"-----BEGIN"),
        tuple(str(line_size).encode()),
        tuple(header_text.encode()),
        tuple(footer_text.encode()),
        tuple(b"-----END"))
    fields = (("header", len(header_line)),
              ("data_bytes", data_bytes),
              ("lines", num_lines),
              ("encoded_chars", len(encoded)),
              ("final_single_byte_chars",
               pad_count),
              ("space_chars",
               encoded.count(b" ")),
              ("text_bytes", len(text)))
    return {"total": total, "header": header_bits,
            "preamble": header_bits,
            "payload": payload_bits,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": Counter(seq),
            "split": split,
            "chunks": 1,
            "chunk_size": line_size,
            "window": line_size,
            "per_chunk": per_entry,
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits": 8 * data_bytes,
            "packed_bytes": data_bytes,
            "metadata": {"bytes": len(text),
                         "pack": 1,
                         "unpack": 2,
                         "files": 1,
                         "name_bytes":
                             len(member_name)},
            "lit_bits": data_bits,
            "rep_bits": byte_pad,
            "exp_bits": 8 * pad_count,
            "uncomp_bits": 8 * dict_bytes,
            "files": 1,
            "extra_n": 0,
            "archive_blocks": 2,
            "fixed": header_bits,
            "covering_counts": Counter(seq),
            "covered_counts": Counter(),
            "distinct": distinct,
            "check": len(text),
            "check_hex": tuple(
                member_name.encode()),
            "data_bytes": data_bytes,
            "data_padded_bytes":
                data_bytes + pad_count,
            "total_bytes": total // 8
            if container_mode != "data_only"
            else data_bytes,
            "trailer": 0,
            "subtotal_bytes":
                data_bytes + pad_count,
            "archive_pad_bytes": pad_count,
            "archive_block": 2,
            "dict_bytes": dict_bytes,
            "header_vals": header_vals,
            "header_hex": header_hex,
            "trailer_vals": (num_lines,
                             len(encoded),
                             pad_count,
                             data_chars),
            "trailer_hex": (
                tuple(footer_line),
                tuple(member_name.encode())),
            "magic": ("-----BEGIN",),
            "namesize": len(member_name),
            "mode": line_size,
            "header_name_padded": len(header_line),
            "trailer_padded": 0,
            "member_name": member_name,
            "end_magic": (0, len(member_name), 0),
            "fields": fields,
            "decode_ok": ok,
            "covered": len(decoded) if ok else 0,
            "consumed": total if ok else 0,
            "trailing": 0,
            "header_block": len(header_line),
            "main_block": len(header_line),
            "file_block": len(header_line),
            "archive_block_bytes":
                len(header_line) + len(footer_line),
            "dir_offset": len(header_line),
            "dir_length": num_lines,
            "offsets": (len(header_line),),
            "header_bytes": header_line,
            "base45_text": text,
            "space_chars":
                encoded.count(b" "),
            "base45_data": payload,
            "base45_encoded": encoded}


_Z85_ALPHA = ("0123456789abcdefghijklmnopqrstu"
              "vwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"
              ".-:+=^!/*?&<>()[]{}@%$#")


def _z85_encode(payload, alphabet_mode,
                padding_mode, container_mode):
    data = payload
    if alphabet_mode == "check":
        digest = hashlib.sha256(
            hashlib.sha256(payload).digest()
            ).digest()
        data = payload + digest[:4]
    pad_count = (-len(data)) % 4
    padded = data + bytes(pad_count)
    chars = []
    for i in range(0, len(padded), 4):
        group = padded[i:i + 4]
        if alphabet_mode == "little":
            value = int.from_bytes(group, "little")
        else:
            value = int.from_bytes(group, "big")
        digits = []
        for power in (85 ** 4, 85 ** 3, 85 ** 2,
                      85, 1):
            digits.append(value // power)
            value %= power
        if alphabet_mode == "rev":
            digits.reverse()
        chars.extend(_Z85_ALPHA[d]
                     for d in digits)
    encoded = "".join(chars)
    if alphabet_mode == "space":
        groups = [encoded[j:j + 8] for j in
                  range(0, len(encoded), 8)]
        encoded = " ".join(groups)
    raw = encoded.encode()
    return raw, len(raw), pad_count


def _z85_decode_encoded(encoded,
                        alphabet_mode):
    try:
        text = encoded.decode("ascii")
    except Exception:
        return None
    if alphabet_mode == "space":
        out = []
        pos = 0
        while pos < len(text):
            group = text[pos:pos + 8]
            if not group:
                return None
            out.append(group)
            pos += len(group)
            if pos < len(text):
                if text[pos] != " ":
                    return None
                pos += 1
                if pos >= len(text):
                    return None
        if any(len(g) != 8 for g in out[:-1]):
            return None
        text = "".join(out)
    if any(c not in _Z85_ALPHA for c in text):
        return None
    if len(text) % 5 != 0:
        return None
    idx = [_Z85_ALPHA.index(c) for c in text]
    raw = bytearray()
    for j in range(0, len(idx), 5):
        ds = idx[j:j + 5]
        if alphabet_mode == "rev":
            ds = list(reversed(ds))
        value = (ds[0] * 85 ** 4 + ds[1] * 85 ** 3
                 + ds[2] * 85 ** 2 + ds[3] * 85
                 + ds[4])
        if value > 4294967295:
            return None
        order = ("little"
                 if alphabet_mode == "little"
                 else "big")
        raw.extend(value.to_bytes(4, order))
    return bytes(raw)


def z85_core(seq, line_size=64,
                alphabet_mode="primary",
                padding_mode="primary",
                line_mode="crlf",
                label_mode="primary",
                container_mode="primary",
                data_mode="wlit"):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    if label_mode == "lower":
        member_name = "identifiers"
    elif label_mode == "longer":
        member_name = "IDENTIFIERS DATA"
    else:
        member_name = "IDENTIFIERS"
    dict_bytes = 0
    if data_mode == "byte8":
        data_bits = 8 * n
        data_bytes = n
        payload = bytes(index[x] % 256 for x in seq)
        byte_pad = 0
    elif data_mode == "utf8":
        payload = "".join(
            str(x) + "\n" for x in seq).encode()
        data_bytes = len(payload)
        data_bits = 8 * data_bytes
        byte_pad = 0
    elif data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
        data_bits = n * wlit
        sym_bytes = (data_bits + 7) // 8
        data_bytes = dict_bytes + sym_bytes
        dictionary = b"".join(
            str(x).encode() + b"\n"
            for x in distinct)
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            sym = (packed << (
                sym_bytes * 8 - data_bits)
                ).to_bytes(sym_bytes, "big") \
                if sym_bytes else b""
        else:
            sym = bytes(sym_bytes)
        payload = dictionary + sym
        byte_pad = sym_bytes * 8 - data_bits
    else:
        data_bits = n * wlit
        data_bytes = (data_bits + 7) // 8
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            payload = (packed << (
                data_bytes * 8 - data_bits)
                ).to_bytes(data_bytes, "big") \
                if data_bytes else b""
        else:
            payload = bytes(data_bytes)
        byte_pad = data_bytes * 8 - data_bits
    eol = b"\r\n" if line_mode == "crlf" else b"\n"
    if container_mode == "crlfs_excluded":
        eol = b""
    if label_mode == "lower":
        header_text = (
            f"-----begin {member_name}-----")
        footer_text = (
            f"-----end {member_name}-----")
    else:
        header_text = (
            f"-----BEGIN {member_name}-----")
        footer_text = (
            f"-----END {member_name}-----")
    header_line = header_text.encode() + eol
    footer_line = footer_text.encode() + eol
    encoded, data_chars, pad_count = \
        _z85_encode(payload, alphabet_mode,
                       padding_mode,
                       container_mode)
    if line_size:
        lines = [encoded[i:i + line_size]
                 for i in range(0, len(encoded),
                                line_size)]
    else:
        lines = [encoded] if encoded else []
    num_lines = len(lines)
    no_frame = container_mode in (
        "no_header_footer",
        "header_footer_excluded")
    frame_head = b"" if no_frame else header_line
    frame_tail = b"" if no_frame else footer_line
    body = b"".join(line + eol for line in lines)
    text = frame_head + body + frame_tail
    split = {
        "header": 0 if no_frame else
            8 * len(header_text),
        "header_crlf": 0 if no_frame else
            8 * len(eol),
        "encoded_chars": 8 * data_chars,
        "encoded_line_crlfs":
            8 * len(eol) * num_lines,
        "footer": 0 if no_frame else
            8 * len(footer_text),
        "footer_crlf": 0 if no_frame else
            8 * len(eol)}
    total = sum(split.values())
    assert total == 8 * len(text), (total, text)
    if container_mode == "data_only":
        total = data_bits
        split = {k: 0 for k in split}
    payload_bits = data_bits
    header_bits = total - payload_bits
    ok = True
    decoded = []
    if container_mode == "data_only":
        decoded = list(seq) if data_mode != "byte8" \
            or v <= 256 else []
        ok = decoded == seq
    else:
        raw = text
        if not no_frame:
            if not raw.startswith(header_line):
                ok = False
            raw = raw[len(header_line):]
            if not raw.endswith(footer_line):
                ok = False
            raw = raw[:len(raw) - len(footer_line)] \
                if footer_line else raw
        if not eol:
            encoded_back = raw
        else:
            rows = raw.split(eol) if raw else []
            if rows and rows[-1] == b"":
                rows = rows[:-1]
            if len(rows) != num_lines:
                ok = False
            encoded_back = b"".join(rows)
        if encoded_back != encoded:
            ok = False
        payload_back = _z85_decode_encoded(
            encoded_back, alphabet_mode)
        if payload_back is None:
            ok = False
            payload_back = b""
        expect_len = data_bytes + (
            4 if alphabet_mode == "check" else 0)
        if len(payload_back) < expect_len:
            ok = False
        if any(payload_back[expect_len:]):
            ok = False
        payload_back = payload_back[:expect_len]
        if alphabet_mode == "check":
            if len(payload_back) < 4:
                ok = False
                payload_back = b""
            else:
                body, chk = (payload_back[:-4],
                             payload_back[-4:])
                digest = hashlib.sha256(
                    hashlib.sha256(body).digest()
                    ).digest()
                if chk != digest[:4]:
                    ok = False
                payload_back = body
        if payload_back != payload:
            ok = False
        if len(payload_back) != data_bytes:
            ok = False
        fork = payload_back
        if data_mode == "byte8":
            decoded = [distinct[b] if b < v else None
                       for b in fork]
        elif data_mode == "utf8":
            decoded = fork.decode().splitlines() \
                if fork else []
        elif data_mode == "dictionary":
            sym = fork[dict_bytes:]
            if wlit and n:
                packed = int.from_bytes(sym, "big")
                total_sym_bits = len(sym) * 8
                decoded = []
                for t in range(n):
                    shift = total_sym_bits \
                        - wlit * (t + 1)
                    decoded.append(distinct[
                        (packed >> shift)
                        & ((1 << wlit) - 1)])
            else:
                decoded = []
        else:
            if wlit and n:
                packed = int.from_bytes(fork, "big")
                decoded = []
                for t in range(n):
                    shift = data_bytes * 8 \
                        - wlit * (t + 1)
                    decoded.append(distinct[
                        (packed >> shift)
                        & ((1 << wlit) - 1)])
            else:
                decoded = []
        ok = bool(ok and decoded == seq)
    elements = []
    element_bases = []
    cumulative = 0
    for t, x in enumerate(seq):
        charge = wlit if data_mode in (
            "wlit", "dictionary") else 8
        cumulative += charge
        elements.append(
            (t + 1, 0, "literal", t + 1, 1,
             (x, index[x]), charge, cumulative))
        element_bases.append(charge)
    allocated = [0.0] * n
    if n:
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + header_bits / n
            else:
                allocated[t] = (wlit if data_mode in
                                ("wlit", "dictionary")
                                else 8) \
                    + header_bits / n
    counts = Counter()
    counts["entry"] = 1
    counts["literal"] = n
    per_entry = ((0, n, "z85", data_mode, n,
                  8 * len(header_line),
                  8 * data_bytes, byte_pad,
                  data_bytes),)
    header_vals = (
        header_text, member_name, line_size,
        alphabet_mode, line_size, data_bytes,
        num_lines, len(header_line),
        len(encoded), pad_count, byte_pad,
        len(text), data_chars, num_lines,
        encoded.count(b" "), len(footer_line),
        len(footer_line), len(text), line_size,
        data_mode, len(header_line), byte_pad)
    header_hex = (
        tuple(member_name.encode()),
        tuple(b"-----BEGIN"),
        tuple(str(line_size).encode()),
        tuple(header_text.encode()),
        tuple(footer_text.encode()),
        tuple(b"-----END"))
    fields = (("header", len(header_line)),
              ("data_bytes", data_bytes),
              ("lines", num_lines),
              ("encoded_chars", len(encoded)),
              ("zero_pad_bytes",
               pad_count),
              ("space_chars",
               encoded.count(b" ")),
              ("text_bytes", len(text)))
    return {"total": total, "header": header_bits,
            "preamble": header_bits,
            "payload": payload_bits,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": Counter(seq),
            "split": split,
            "chunks": 1,
            "chunk_size": line_size,
            "window": line_size,
            "per_chunk": per_entry,
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits": 8 * data_bytes,
            "packed_bytes": data_bytes,
            "metadata": {"bytes": len(text),
                         "pack": 1,
                         "unpack": 2,
                         "files": 1,
                         "name_bytes":
                             len(member_name)},
            "lit_bits": data_bits,
            "rep_bits": byte_pad,
            "exp_bits": 8 * pad_count,
            "uncomp_bits": 8 * dict_bytes,
            "files": 1,
            "extra_n": 0,
            "archive_blocks": 2,
            "fixed": header_bits,
            "covering_counts": Counter(seq),
            "covered_counts": Counter(),
            "distinct": distinct,
            "check": len(text),
            "check_hex": tuple(
                member_name.encode()),
            "data_bytes": data_bytes,
            "data_padded_bytes":
                data_bytes + pad_count,
            "total_bytes": total // 8
            if container_mode != "data_only"
            else data_bytes,
            "trailer": 0,
            "subtotal_bytes":
                data_bytes + pad_count,
            "archive_pad_bytes": pad_count,
            "archive_block": 2,
            "dict_bytes": dict_bytes,
            "header_vals": header_vals,
            "header_hex": header_hex,
            "trailer_vals": (num_lines,
                             len(encoded),
                             pad_count,
                             data_chars),
            "trailer_hex": (
                tuple(footer_line),
                tuple(member_name.encode())),
            "magic": ("-----BEGIN",),
            "namesize": len(member_name),
            "mode": line_size,
            "header_name_padded": len(header_line),
            "trailer_padded": 0,
            "member_name": member_name,
            "end_magic": (0, len(member_name), 0),
            "fields": fields,
            "decode_ok": ok,
            "covered": len(decoded) if ok else 0,
            "consumed": total if ok else 0,
            "trailing": 0,
            "header_block": len(header_line),
            "main_block": len(header_line),
            "file_block": len(header_line),
            "archive_block_bytes":
                len(header_line) + len(footer_line),
            "dir_offset": len(header_line),
            "dir_length": num_lines,
            "offsets": (len(header_line),),
            "header_bytes": header_line,
            "z85_text": text,
            "space_chars":
                encoded.count(b" "),
            "z85_data": payload,
            "z85_encoded": encoded}


_BASE91_ALPHA = ("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
                 "abcdefghijklmnopqrstuvwxyz"
                 "0123456789!#$%&()*+,./:;<=>?"
                 "@[]^_`{|}~\"")


def _base91_alpha(mode):
    if mode == "rev_alpha":
        return _BASE91_ALPHA[::-1]
    return _BASE91_ALPHA


def _base91_encode_raw(data, mode):
    alpha = _base91_alpha(mode)
    b = 0
    n = 0
    c13 = 0
    c14 = 0
    pairs = 0
    chars = []
    for byte in data:
        b |= byte << n
        n += 8
        if n > 13:
            v = b & 8191
            if v > 88:
                b >>= 13
                n -= 13
                c13 += 1
            else:
                v = b & 16383
                b >>= 14
                n -= 14
                c14 += 1
            pairs += 1
            pair = [alpha[v % 91],
                    alpha[v // 91]]
            if mode == "swap":
                pair.reverse()
            chars.extend(pair)
    final_n = n
    final_b = b
    flush = 0
    if n > 0:
        flush = 1
        tail = [alpha[b % 91]]
        if n > 7 or b > 90:
            flush = 2
            tail.append(alpha[b // 91])
            if mode == "swap":
                tail.reverse()
        chars.extend(tail)
    stats = (c13, c14, pairs, final_n,
             final_b, flush)
    return "".join(chars), stats


def _base91_encode(payload, alphabet_mode,
                   padding_mode, container_mode):
    data = payload
    if alphabet_mode == "check":
        digest = hashlib.sha256(
            hashlib.sha256(payload).digest()
            ).digest()
        data = payload + digest[:4]
    encoded, stats = _base91_encode_raw(
        data, alphabet_mode)
    if alphabet_mode == "space":
        groups = [encoded[j:j + 8] for j in
                  range(0, len(encoded), 8)]
        encoded = " ".join(groups)
    raw = encoded.encode()
    return raw, len(raw), stats


def _base91_decode_encoded(encoded,
                           alphabet_mode):
    try:
        text = encoded.decode("ascii")
    except Exception:
        return None
    if alphabet_mode == "space":
        out = []
        pos = 0
        while pos < len(text):
            group = text[pos:pos + 8]
            if not group:
                return None
            out.append(group)
            pos += len(group)
            if pos < len(text):
                if text[pos] != " ":
                    return None
                pos += 1
                if pos >= len(text):
                    return None
        if any(len(g) != 8 for g in out[:-1]):
            return None
        text = "".join(out)
    alpha = _base91_alpha(alphabet_mode)
    if any(c not in alpha for c in text):
        return None
    idx = [alpha.index(c) for c in text]
    raw = bytearray()
    b = 0
    n = 0
    i = 0
    while i + 1 < len(idx):
        c0, c1 = idx[i], idx[i + 1]
        if alphabet_mode == "swap":
            v = c1 + 91 * c0
        else:
            v = c0 + 91 * c1
        b |= v << n
        n += 13 if (v & 8191) > 88 else 14
        while n > 7:
            raw.append(b & 255)
            b >>= 8
            n -= 8
        i += 2
    if i < len(idx):
        b |= idx[i] << n
        if n > 0:
            raw.append(b & 255)
    back = bytes(raw)
    again, _stats = _base91_encode_raw(
        back, alphabet_mode)
    if again != text:
        return None
    return back


def base91_core(seq, line_size=64,
                alphabet_mode="primary",
                padding_mode="primary",
                line_mode="crlf",
                label_mode="primary",
                container_mode="primary",
                data_mode="wlit"):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    if label_mode == "lower":
        member_name = "identifiers"
    elif label_mode == "longer":
        member_name = "IDENTIFIERS DATA"
    else:
        member_name = "IDENTIFIERS"
    dict_bytes = 0
    if data_mode == "byte8":
        data_bits = 8 * n
        data_bytes = n
        payload = bytes(index[x] % 256 for x in seq)
        byte_pad = 0
    elif data_mode == "utf8":
        payload = "".join(
            str(x) + "\n" for x in seq).encode()
        data_bytes = len(payload)
        data_bits = 8 * data_bytes
        byte_pad = 0
    elif data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
        data_bits = n * wlit
        sym_bytes = (data_bits + 7) // 8
        data_bytes = dict_bytes + sym_bytes
        dictionary = b"".join(
            str(x).encode() + b"\n"
            for x in distinct)
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            sym = (packed << (
                sym_bytes * 8 - data_bits)
                ).to_bytes(sym_bytes, "big") \
                if sym_bytes else b""
        else:
            sym = bytes(sym_bytes)
        payload = dictionary + sym
        byte_pad = sym_bytes * 8 - data_bits
    else:
        data_bits = n * wlit
        data_bytes = (data_bits + 7) // 8
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            payload = (packed << (
                data_bytes * 8 - data_bits)
                ).to_bytes(data_bytes, "big") \
                if data_bytes else b""
        else:
            payload = bytes(data_bytes)
        byte_pad = data_bytes * 8 - data_bits
    eol = b"\r\n" if line_mode == "crlf" else b"\n"
    if container_mode == "crlfs_excluded":
        eol = b""
    if label_mode == "lower":
        header_text = (
            f"-----begin {member_name}-----")
        footer_text = (
            f"-----end {member_name}-----")
    else:
        header_text = (
            f"-----BEGIN {member_name}-----")
        footer_text = (
            f"-----END {member_name}-----")
    header_line = header_text.encode() + eol
    footer_line = footer_text.encode() + eol
    encoded, data_chars, stats = \
        _base91_encode(payload, alphabet_mode,
                       padding_mode,
                       container_mode)
    (chunk13, chunk14, pair_count, final_n,
     final_b, pad_count) = stats
    if line_size:
        lines = [encoded[i:i + line_size]
                 for i in range(0, len(encoded),
                                line_size)]
    else:
        lines = [encoded] if encoded else []
    num_lines = len(lines)
    no_frame = container_mode in (
        "no_header_footer",
        "header_footer_excluded")
    frame_head = b"" if no_frame else header_line
    frame_tail = b"" if no_frame else footer_line
    body = b"".join(line + eol for line in lines)
    text = frame_head + body + frame_tail
    split = {
        "header": 0 if no_frame else
            8 * len(header_text),
        "header_crlf": 0 if no_frame else
            8 * len(eol),
        "encoded_chars": 8 * data_chars,
        "encoded_line_crlfs":
            8 * len(eol) * num_lines,
        "footer": 0 if no_frame else
            8 * len(footer_text),
        "footer_crlf": 0 if no_frame else
            8 * len(eol)}
    total = sum(split.values())
    assert total == 8 * len(text), (total, text)
    if container_mode == "data_only":
        total = data_bits
        split = {k: 0 for k in split}
    payload_bits = data_bits
    header_bits = total - payload_bits
    ok = True
    decoded = []
    if container_mode == "data_only":
        decoded = list(seq) if data_mode != "byte8" \
            or v <= 256 else []
        ok = decoded == seq
    else:
        raw = text
        if not no_frame:
            if not raw.startswith(header_line):
                ok = False
            raw = raw[len(header_line):]
            if not raw.endswith(footer_line):
                ok = False
            raw = raw[:len(raw) - len(footer_line)] \
                if footer_line else raw
        if not eol:
            encoded_back = raw
        else:
            rows = raw.split(eol) if raw else []
            if rows and rows[-1] == b"":
                rows = rows[:-1]
            if len(rows) != num_lines:
                ok = False
            encoded_back = b"".join(rows)
        if encoded_back != encoded:
            ok = False
        payload_back = _base91_decode_encoded(
            encoded_back, alphabet_mode)
        if payload_back is None:
            ok = False
            payload_back = b""
        expect_len = data_bytes + (
            4 if alphabet_mode == "check" else 0)
        if len(payload_back) != expect_len:
            ok = False
        if alphabet_mode == "check":
            if len(payload_back) < 4:
                ok = False
                payload_back = b""
            else:
                body, chk = (payload_back[:-4],
                             payload_back[-4:])
                digest = hashlib.sha256(
                    hashlib.sha256(body).digest()
                    ).digest()
                if chk != digest[:4]:
                    ok = False
                payload_back = body
        if payload_back != payload:
            ok = False
        if len(payload_back) != data_bytes:
            ok = False
        fork = payload_back
        if data_mode == "byte8":
            decoded = [distinct[b] if b < v else None
                       for b in fork]
        elif data_mode == "utf8":
            decoded = fork.decode().splitlines() \
                if fork else []
        elif data_mode == "dictionary":
            sym = fork[dict_bytes:]
            if wlit and n:
                packed = int.from_bytes(sym, "big")
                total_sym_bits = len(sym) * 8
                decoded = []
                for t in range(n):
                    shift = total_sym_bits \
                        - wlit * (t + 1)
                    decoded.append(distinct[
                        (packed >> shift)
                        & ((1 << wlit) - 1)])
            else:
                decoded = []
        else:
            if wlit and n:
                packed = int.from_bytes(fork, "big")
                decoded = []
                for t in range(n):
                    shift = data_bytes * 8 \
                        - wlit * (t + 1)
                    decoded.append(distinct[
                        (packed >> shift)
                        & ((1 << wlit) - 1)])
            else:
                decoded = []
        ok = bool(ok and decoded == seq)
    elements = []
    element_bases = []
    cumulative = 0
    for t, x in enumerate(seq):
        charge = wlit if data_mode in (
            "wlit", "dictionary") else 8
        cumulative += charge
        elements.append(
            (t + 1, 0, "literal", t + 1, 1,
             (x, index[x]), charge, cumulative))
        element_bases.append(charge)
    allocated = [0.0] * n
    if n:
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + header_bits / n
            else:
                allocated[t] = (wlit if data_mode in
                                ("wlit", "dictionary")
                                else 8) \
                    + header_bits / n
    counts = Counter()
    counts["entry"] = 1
    counts["literal"] = n
    per_entry = ((0, n, "base91", data_mode, n,
                  8 * len(header_line),
                  8 * data_bytes, byte_pad,
                  data_bytes),)
    header_vals = (
        header_text, member_name, line_size,
        alphabet_mode, line_size, data_bytes,
        num_lines, len(header_line),
        len(encoded), pad_count, byte_pad,
        len(text), data_chars, num_lines,
        encoded.count(b" "), len(footer_line),
        len(footer_line), len(text), line_size,
        data_mode, len(header_line), byte_pad)
    header_hex = (
        tuple(member_name.encode()),
        tuple(b"-----BEGIN"),
        tuple(str(line_size).encode()),
        tuple(header_text.encode()),
        tuple(footer_text.encode()),
        tuple(b"-----END"))
    fields = (("header", len(header_line)),
              ("data_bytes", data_bytes),
              ("lines", num_lines),
              ("encoded_chars", len(encoded)),
              ("final_flush_chars",
               pad_count),
              ("space_chars",
               encoded.count(b" ")),
              ("text_bytes", len(text)),
              ("chunk13_count", chunk13),
              ("chunk14_count", chunk14),
              ("pair_count", pair_count),
              ("final_n", final_n),
              ("final_b", final_b))
    return {"total": total, "header": header_bits,
            "preamble": header_bits,
            "payload": payload_bits,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": Counter(seq),
            "split": split,
            "chunks": 1,
            "chunk_size": line_size,
            "window": line_size,
            "per_chunk": per_entry,
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits": 8 * data_bytes,
            "packed_bytes": data_bytes,
            "metadata": {"bytes": len(text),
                         "pack": 1,
                         "unpack": 2,
                         "files": 1,
                         "name_bytes":
                             len(member_name)},
            "lit_bits": data_bits,
            "rep_bits": byte_pad,
            "exp_bits": 8 * pad_count,
            "uncomp_bits": 8 * dict_bytes,
            "files": 1,
            "extra_n": 0,
            "archive_blocks": 2,
            "fixed": header_bits,
            "covering_counts": Counter(seq),
            "covered_counts": Counter(),
            "distinct": distinct,
            "check": len(text),
            "check_hex": tuple(
                member_name.encode()),
            "data_bytes": data_bytes,
            "data_padded_bytes":
                data_bytes + pad_count,
            "total_bytes": total // 8
            if container_mode != "data_only"
            else data_bytes,
            "trailer": 0,
            "subtotal_bytes":
                data_bytes + pad_count,
            "archive_pad_bytes": pad_count,
            "archive_block": 2,
            "dict_bytes": dict_bytes,
            "header_vals": header_vals,
            "header_hex": header_hex,
            "trailer_vals": (num_lines,
                             len(encoded),
                             pad_count,
                             data_chars),
            "trailer_hex": (
                tuple(footer_line),
                tuple(member_name.encode())),
            "magic": ("-----BEGIN",),
            "namesize": len(member_name),
            "mode": line_size,
            "header_name_padded": len(header_line),
            "trailer_padded": 0,
            "member_name": member_name,
            "end_magic": (0, len(member_name), 0),
            "fields": fields,
            "decode_ok": ok,
            "covered": len(decoded) if ok else 0,
            "consumed": total if ok else 0,
            "trailing": 0,
            "header_block": len(header_line),
            "main_block": len(header_line),
            "file_block": len(header_line),
            "archive_block_bytes":
                len(header_line) + len(footer_line),
            "dir_offset": len(header_line),
            "dir_length": num_lines,
            "offsets": (len(header_line),),
            "header_bytes": header_line,
            "base91_text": text,
            "space_chars":
                encoded.count(b" "),
            "base91_data": payload,
            "base91_encoded": encoded}


def _qp_tok_len(data, i, cur, limit, mode):
    b = data[i]
    if b in (32, 9):
        if mode == "escape_ws" or \
                i == len(data) - 1:
            return 3
        nxt = _qp_tok_len(data, i + 1,
                          cur + 1, limit, mode)
        return 3 if cur + 1 + nxt > limit else 1
    if (33 <= b <= 60 or 62 <= b <= 126) and \
            not (mode == "escape_dot_dash"
                 and b in (46, 45)):
        return 1
    return 3


def _qp_token(data, i, cur, limit, mode):
    b = data[i]
    ln = _qp_tok_len(data, i, cur, limit, mode)
    if ln == 1:
        kind = "litws" if b in (32, 9) \
            else "literal"
        return bytes([b]), kind
    fmt = "=%02x" if mode == "lower_hex" \
        else "=%02X"
    kind = "escws" if b in (32, 9) else "escaped"
    return (fmt % b).encode(), kind


def _qp_encode_raw(data, mode, line_size, eol):
    limit = line_size - 1 if line_size \
        else 10 ** 9
    lines = []
    cur = bytearray()
    counts = {"literal": 0, "escaped": 0,
              "litws": 0, "escws": 0}
    for i in range(len(data)):
        while True:
            tok, kind = _qp_token(
                data, i, len(cur), limit, mode)
            if line_size and cur and \
                    len(cur) + len(tok) > limit:
                lines.append(bytes(cur))
                cur = bytearray()
                continue
            break
        cur += tok
        counts[kind] += 1
    if cur:
        lines.append(bytes(cur))
    soft = len(lines) - 1 if lines else 0
    body = b"".join(
        row + b"=" + eol for row in lines[:-1])
    if lines:
        body += lines[-1]
    encoded_chars = sum(len(r) for r in lines)
    phys = [len(r) + (1 if j < soft else 0)
            for j, r in enumerate(lines)]
    stats = (counts["literal"],
             counts["escaped"],
             counts["litws"], counts["escws"],
             soft, encoded_chars,
             max(phys) if phys else 0,
             round(sum(phys) / len(phys), 12)
             if phys else 0.0)
    return body, encoded_chars, stats, lines


def _qp_encode(payload, alphabet_mode,
               line_size, eol):
    data = payload
    if alphabet_mode == "check":
        digest = hashlib.sha256(
            hashlib.sha256(payload).digest()
            ).digest()
        data = payload + digest[:4]
    return _qp_encode_raw(data, alphabet_mode,
                          line_size, eol)


def _qp_decode_body(body, mode, line_size,
                    eol, line_lens):
    # body includes final eol if lines present
    if not body:
        return b"" if not line_lens else None
    if eol:
        if not body.endswith(eol):
            return None
        rows = body[:-len(eol)].split(eol)
        if len(rows) != len(line_lens):
            return None
        contents = []
        for j, row in enumerate(rows):
            if line_size and \
                    len(row) > line_size:
                return None
            if j < len(rows) - 1:
                if not row.endswith(b"="):
                    return None
                content = row[:-1]
            else:
                content = row
            if content[-1:] in (b" ", b"\t"):
                return None
            contents.append(content)
    else:
        contents = []
        pos = 0
        for j, ln in enumerate(line_lens):
            content = body[pos:pos + ln]
            if len(content) != ln:
                return None
            pos += ln
            if j < len(line_lens) - 1:
                if body[pos:pos + 1] != b"=":
                    return None
                pos += 1
            if content[-1:] in (b" ", b"\t"):
                return None
            contents.append(content)
        if pos != len(body):
            return None
    if [len(c) for c in contents] != line_lens:
        return None
    text = b"".join(contents)
    hexd = b"0123456789abcdef" \
        if mode == "lower_hex" \
        else b"0123456789ABCDEF"
    out = bytearray()
    i = 0
    while i < len(text):
        c = text[i]
        if c == 61:
            if i + 2 >= len(text):
                return None
            h = text[i + 1:i + 3]
            if any(x not in hexd for x in h):
                return None
            out.append(int(h, 16))
            i += 3
        elif c in (32, 9) or 33 <= c <= 60 \
                or 62 <= c <= 126:
            out.append(c)
            i += 1
        else:
            return None
    back = bytes(out)
    again, _c, _s, _l = _qp_encode_raw(
        back, mode, line_size, eol)
    expect = again + (eol if _l else b"")
    if expect != body:
        return None
    return back


def qp_core(seq, line_size=76,
                alphabet_mode="primary",
                padding_mode="primary",
                line_mode="crlf",
                label_mode="primary",
                container_mode="primary",
                data_mode="wlit"):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    if label_mode == "lower":
        member_name = "identifiers"
    elif label_mode == "longer":
        member_name = "IDENTIFIERS DATA"
    else:
        member_name = "IDENTIFIERS"
    dict_bytes = 0
    if data_mode == "byte8":
        data_bits = 8 * n
        data_bytes = n
        payload = bytes(index[x] % 256 for x in seq)
        byte_pad = 0
    elif data_mode == "utf8":
        payload = "".join(
            str(x) + "\n" for x in seq).encode()
        data_bytes = len(payload)
        data_bits = 8 * data_bytes
        byte_pad = 0
    elif data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
        data_bits = n * wlit
        sym_bytes = (data_bits + 7) // 8
        data_bytes = dict_bytes + sym_bytes
        dictionary = b"".join(
            str(x).encode() + b"\n"
            for x in distinct)
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            sym = (packed << (
                sym_bytes * 8 - data_bits)
                ).to_bytes(sym_bytes, "big") \
                if sym_bytes else b""
        else:
            sym = bytes(sym_bytes)
        payload = dictionary + sym
        byte_pad = sym_bytes * 8 - data_bits
    else:
        data_bits = n * wlit
        data_bytes = (data_bits + 7) // 8
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            payload = (packed << (
                data_bytes * 8 - data_bits)
                ).to_bytes(data_bytes, "big") \
                if data_bytes else b""
        else:
            payload = bytes(data_bytes)
        byte_pad = data_bytes * 8 - data_bits
    eol = b"\r\n" if line_mode == "crlf" else b"\n"
    if container_mode == "crlfs_excluded":
        eol = b""
    if label_mode == "lower":
        header_text = (
            f"-----begin {member_name}-----")
        footer_text = (
            f"-----end {member_name}-----")
    else:
        header_text = (
            f"-----BEGIN {member_name}-----")
        footer_text = (
            f"-----END {member_name}-----")
    header_line = header_text.encode() + eol
    footer_line = footer_text.encode() + eol
    encoded, data_chars, stats, lines = \
        _qp_encode(payload, alphabet_mode,
                   line_size, eol)
    (lit_count, esc_count, litws_count,
     escws_count, pad_count, _enc_chars,
     max_line_len, mean_line_len) = stats
    num_lines = len(lines)
    no_frame = container_mode in (
        "no_header_footer",
        "header_footer_excluded")
    frame_head = b"" if no_frame else header_line
    frame_tail = b"" if no_frame else footer_line
    body = encoded + (eol if lines else b"")
    text = frame_head + body + frame_tail
    split = {
        "header": 0 if no_frame else
            8 * len(header_text),
        "header_crlf": 0 if no_frame else
            8 * len(eol),
        "literal_chars": 8 * lit_count,
        "escaped_triplets": 24 * esc_count,
        "literal_space_tab": 8 * litws_count,
        "escaped_space_tab": 24 * escws_count,
        "soft_breaks": 8 * pad_count,
        "soft_break_crlfs":
            8 * len(eol) * pad_count,
        "final_crlf": 8 * len(eol)
            if lines else 0,
        "footer": 0 if no_frame else
            8 * len(footer_text),
        "footer_crlf": 0 if no_frame else
            8 * len(eol)}
    total = sum(split.values())
    assert total == 8 * len(text), (total, text)
    if container_mode == "data_only":
        total = data_bits
        split = {k: 0 for k in split}
    payload_bits = data_bits
    header_bits = total - payload_bits
    ok = True
    decoded = []
    if container_mode == "data_only":
        decoded = list(seq) if data_mode != "byte8" \
            or v <= 256 else []
        ok = decoded == seq
    else:
        raw = text
        if not no_frame:
            if not raw.startswith(header_line):
                ok = False
            raw = raw[len(header_line):]
            if not raw.endswith(footer_line):
                ok = False
            raw = raw[:len(raw) - len(footer_line)] \
                if footer_line else raw
        encoded_back = raw
        if encoded_back != body:
            ok = False
        payload_back = _qp_decode_body(
            encoded_back, alphabet_mode,
            line_size, eol,
            [len(r) for r in lines])
        if payload_back is None:
            ok = False
            payload_back = b""
        expect_len = data_bytes + (
            4 if alphabet_mode == "check" else 0)
        if len(payload_back) != expect_len:
            ok = False
        if alphabet_mode == "check":
            if len(payload_back) < 4:
                ok = False
                payload_back = b""
            else:
                body, chk = (payload_back[:-4],
                             payload_back[-4:])
                digest = hashlib.sha256(
                    hashlib.sha256(body).digest()
                    ).digest()
                if chk != digest[:4]:
                    ok = False
                payload_back = body
        if payload_back != payload:
            ok = False
        if len(payload_back) != data_bytes:
            ok = False
        fork = payload_back
        if data_mode == "byte8":
            decoded = [distinct[b] if b < v else None
                       for b in fork]
        elif data_mode == "utf8":
            decoded = fork.decode().splitlines() \
                if fork else []
        elif data_mode == "dictionary":
            sym = fork[dict_bytes:]
            if wlit and n:
                packed = int.from_bytes(sym, "big")
                total_sym_bits = len(sym) * 8
                decoded = []
                for t in range(n):
                    shift = total_sym_bits \
                        - wlit * (t + 1)
                    decoded.append(distinct[
                        (packed >> shift)
                        & ((1 << wlit) - 1)])
            else:
                decoded = []
        else:
            if wlit and n:
                packed = int.from_bytes(fork, "big")
                decoded = []
                for t in range(n):
                    shift = data_bytes * 8 \
                        - wlit * (t + 1)
                    decoded.append(distinct[
                        (packed >> shift)
                        & ((1 << wlit) - 1)])
            else:
                decoded = []
        ok = bool(ok and decoded == seq)
    elements = []
    element_bases = []
    cumulative = 0
    for t, x in enumerate(seq):
        charge = wlit if data_mode in (
            "wlit", "dictionary") else 8
        cumulative += charge
        elements.append(
            (t + 1, 0, "literal", t + 1, 1,
             (x, index[x]), charge, cumulative))
        element_bases.append(charge)
    allocated = [0.0] * n
    if n:
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + header_bits / n
            else:
                allocated[t] = (wlit if data_mode in
                                ("wlit", "dictionary")
                                else 8) \
                    + header_bits / n
    counts = Counter()
    counts["entry"] = 1
    counts["literal"] = n
    per_entry = ((0, n, "qp", data_mode, n,
                  8 * len(header_line),
                  8 * data_bytes, byte_pad,
                  data_bytes),)
    header_vals = (
        header_text, member_name, line_size,
        alphabet_mode, line_size, data_bytes,
        num_lines, len(header_line),
        data_chars, pad_count, byte_pad,
        len(text), data_chars, num_lines,
        litws_count, len(footer_line),
        len(footer_line), len(text), line_size,
        data_mode, len(header_line), byte_pad)
    header_hex = (
        tuple(member_name.encode()),
        tuple(b"-----BEGIN"),
        tuple(str(line_size).encode()),
        tuple(header_text.encode()),
        tuple(footer_text.encode()),
        tuple(b"-----END"))
    fields = (("header", len(header_line)),
              ("data_bytes", data_bytes),
              ("lines", num_lines),
              ("encoded_chars", data_chars),
              ("soft_breaks",
               pad_count),
              ("literal_space_tab",
               litws_count),
              ("text_bytes", len(text)),
              ("literal_count", lit_count),
              ("escaped_count", esc_count),
              ("escaped_space_tab",
               escws_count),
              ("max_line_len", max_line_len),
              ("mean_line_len",
               mean_line_len))
    return {"total": total, "header": header_bits,
            "preamble": header_bits,
            "payload": payload_bits,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": Counter(seq),
            "split": split,
            "chunks": 1,
            "chunk_size": line_size,
            "window": line_size,
            "per_chunk": per_entry,
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits": 8 * data_bytes,
            "packed_bytes": data_bytes,
            "metadata": {"bytes": len(text),
                         "pack": 1,
                         "unpack": 2,
                         "files": 1,
                         "name_bytes":
                             len(member_name)},
            "lit_bits": data_bits,
            "rep_bits": byte_pad,
            "exp_bits": 8 * pad_count,
            "uncomp_bits": 8 * dict_bytes,
            "files": 1,
            "extra_n": 0,
            "archive_blocks": 2,
            "fixed": header_bits,
            "covering_counts": Counter(seq),
            "covered_counts": Counter(),
            "distinct": distinct,
            "check": len(text),
            "check_hex": tuple(
                member_name.encode()),
            "data_bytes": data_bytes,
            "data_padded_bytes":
                data_bytes + pad_count,
            "total_bytes": total // 8
            if container_mode != "data_only"
            else data_bytes,
            "trailer": 0,
            "subtotal_bytes":
                data_bytes + pad_count,
            "archive_pad_bytes": pad_count,
            "archive_block": 2,
            "dict_bytes": dict_bytes,
            "header_vals": header_vals,
            "header_hex": header_hex,
            "trailer_vals": (num_lines,
                             data_chars,
                             pad_count,
                             data_chars),
            "trailer_hex": (
                tuple(footer_line),
                tuple(member_name.encode())),
            "magic": ("-----BEGIN",),
            "namesize": len(member_name),
            "mode": line_size,
            "header_name_padded": len(header_line),
            "trailer_padded": 0,
            "member_name": member_name,
            "end_magic": (0, len(member_name), 0),
            "fields": fields,
            "decode_ok": ok,
            "covered": len(decoded) if ok else 0,
            "consumed": total if ok else 0,
            "trailing": 0,
            "header_block": len(header_line),
            "main_block": len(header_line),
            "file_block": len(header_line),
            "archive_block_bytes":
                len(header_line) + len(footer_line),
            "dir_offset": len(header_line),
            "dir_length": num_lines,
            "offsets": (len(header_line),),
            "header_bytes": header_line,
            "qp_text": text,
            "space_chars": litws_count,
            "qp_data": payload,
            "qp_encoded": encoded}


_PCT_UNRES = set(
    b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    b"abcdefghijklmnopqrstuvwxyz"
    b"0123456789-._~")
_PCT_SUB = set(b"!$&'()*+,;=")


def _pct_literal(byte, mode):
    if mode == "escape_tilde" and byte == 126:
        return False
    if byte in _PCT_UNRES:
        return True
    if mode == "subdelims" and \
            byte in _PCT_SUB:
        return True
    if mode == "path" and byte in (47, 58):
        return True
    return False


def _pct_token(byte, mode):
    if mode == "form_plus" and byte == 32:
        return b"+", "plus"
    if _pct_literal(byte, mode):
        return bytes([byte]), "literal"
    fmt = "%%%02x" if mode == "lower_hex" \
        else "%%%02X"
    return (fmt % byte).encode(), "escaped"


def _pct_encode_raw(data, mode, line_size, eol):
    lines = []
    cur = bytearray()
    counts = {"literal": 0, "escaped": 0,
              "space": 0, "plus": 0}
    for byte in data:
        tok, kind = _pct_token(byte, mode)
        if line_size and cur and \
                len(cur) + len(tok) > line_size:
            lines.append(bytes(cur))
            cur = bytearray()
        cur += tok
        counts[kind] += 1
        if kind == "plus":
            counts["literal"] += 1
        if byte == 32:
            counts["space"] += 1
    if cur:
        lines.append(bytes(cur))
    pad_count = len(lines) - 1 if lines else 0
    body = eol.join(lines)
    encoded_chars = sum(len(r) for r in lines)
    phys = [len(r) for r in lines]
    stats = (counts["literal"],
             counts["escaped"],
             counts["space"], counts["plus"],
             pad_count, encoded_chars,
             max(phys) if phys else 0,
             round(sum(phys) / len(phys), 12)
             if phys else 0.0)
    return body, encoded_chars, stats, lines


def _pct_encode(payload, alphabet_mode,
                line_size, eol):
    data = payload
    if alphabet_mode == "check":
        digest = hashlib.sha256(
            hashlib.sha256(payload).digest()
            ).digest()
        data = payload + digest[:4]
    return _pct_encode_raw(data, alphabet_mode,
                           line_size, eol)


def _pct_decode_body(body, mode, line_size,
                     eol, line_lens):
    if not body:
        return b"" if not line_lens else None
    if eol:
        if not body.endswith(eol):
            return None
        rows = body[:-len(eol)].split(eol)
        if len(rows) != len(line_lens):
            return None
        contents = rows
    else:
        contents = []
        pos = 0
        for ln in line_lens:
            content = body[pos:pos + ln]
            if len(content) != ln:
                return None
            pos += ln
            contents.append(content)
        if pos != len(body):
            return None
    if [len(c) for c in contents] != line_lens:
        return None
    for row in contents:
        if line_size and len(row) > line_size:
            return None
        if row[-1:] in (b" ", b"\t"):
            return None
    text = b"".join(contents)
    hexd = b"0123456789abcdef" \
        if mode == "lower_hex" \
        else b"0123456789ABCDEF"
    out = bytearray()
    i = 0
    while i < len(text):
        c = text[i]
        if c == 37:
            if i + 2 >= len(text):
                return None
            h = text[i + 1:i + 3]
            if any(x not in hexd for x in h):
                return None
            out.append(int(h, 16))
            i += 3
        elif mode == "form_plus" and c == 43:
            out.append(32)
            i += 1
        elif _pct_literal(c, mode):
            out.append(c)
            i += 1
        else:
            return None
    back = bytes(out)
    again, _c, _s, _l = _pct_encode_raw(
        back, mode, line_size, eol)
    expect = again + (eol if _l else b"")
    if expect != body:
        return None
    return back


def pct_core(seq, line_size=64,
                alphabet_mode="primary",
                padding_mode="primary",
                line_mode="crlf",
                label_mode="primary",
                container_mode="primary",
                data_mode="wlit"):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    if label_mode == "lower":
        member_name = "identifiers"
    elif label_mode == "longer":
        member_name = "IDENTIFIERS DATA"
    else:
        member_name = "IDENTIFIERS"
    dict_bytes = 0
    if data_mode == "byte8":
        data_bits = 8 * n
        data_bytes = n
        payload = bytes(index[x] % 256 for x in seq)
        byte_pad = 0
    elif data_mode == "utf8":
        payload = "".join(
            str(x) + "\n" for x in seq).encode()
        data_bytes = len(payload)
        data_bits = 8 * data_bytes
        byte_pad = 0
    elif data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
        data_bits = n * wlit
        sym_bytes = (data_bits + 7) // 8
        data_bytes = dict_bytes + sym_bytes
        dictionary = b"".join(
            str(x).encode() + b"\n"
            for x in distinct)
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            sym = (packed << (
                sym_bytes * 8 - data_bits)
                ).to_bytes(sym_bytes, "big") \
                if sym_bytes else b""
        else:
            sym = bytes(sym_bytes)
        payload = dictionary + sym
        byte_pad = sym_bytes * 8 - data_bits
    else:
        data_bits = n * wlit
        data_bytes = (data_bits + 7) // 8
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            payload = (packed << (
                data_bytes * 8 - data_bits)
                ).to_bytes(data_bytes, "big") \
                if data_bytes else b""
        else:
            payload = bytes(data_bytes)
        byte_pad = data_bytes * 8 - data_bits
    eol = b"\r\n" if line_mode == "crlf" else b"\n"
    if container_mode == "crlfs_excluded":
        eol = b""
    if label_mode == "lower":
        header_text = (
            f"-----begin {member_name}-----")
        footer_text = (
            f"-----end {member_name}-----")
    else:
        header_text = (
            f"-----BEGIN {member_name}-----")
        footer_text = (
            f"-----END {member_name}-----")
    header_line = header_text.encode() + eol
    footer_line = footer_text.encode() + eol
    encoded, data_chars, stats, lines = \
        _pct_encode(payload, alphabet_mode,
                   line_size, eol)
    (lit_count, esc_count, litws_count,
     escws_count, pad_count, _enc_chars,
     max_line_len, mean_line_len) = stats
    num_lines = len(lines)
    no_frame = container_mode in (
        "no_header_footer",
        "header_footer_excluded")
    frame_head = b"" if no_frame else header_line
    frame_tail = b"" if no_frame else footer_line
    body = encoded + (eol if lines else b"")
    text = frame_head + body + frame_tail
    split = {
        "header": 0 if no_frame else
            8 * len(header_text),
        "header_crlf": 0 if no_frame else
            8 * len(eol),
        "literal_chars": 8 * lit_count,
        "percent_triplets": 24 * esc_count,
        "line_crlfs":
            8 * len(eol) * pad_count,
        "final_crlf": 8 * len(eol)
            if lines else 0,
        "footer": 0 if no_frame else
            8 * len(footer_text),
        "footer_crlf": 0 if no_frame else
            8 * len(eol)}
    total = sum(split.values())
    assert total == 8 * len(text), (total, text)
    if container_mode == "data_only":
        total = data_bits
        split = {k: 0 for k in split}
    payload_bits = data_bits
    header_bits = total - payload_bits
    ok = True
    decoded = []
    if container_mode == "data_only":
        decoded = list(seq) if data_mode != "byte8" \
            or v <= 256 else []
        ok = decoded == seq
    else:
        raw = text
        if not no_frame:
            if not raw.startswith(header_line):
                ok = False
            raw = raw[len(header_line):]
            if not raw.endswith(footer_line):
                ok = False
            raw = raw[:len(raw) - len(footer_line)] \
                if footer_line else raw
        encoded_back = raw
        if encoded_back != body:
            ok = False
        payload_back = _pct_decode_body(
            encoded_back, alphabet_mode,
            line_size, eol,
            [len(r) for r in lines])
        if payload_back is None:
            ok = False
            payload_back = b""
        expect_len = data_bytes + (
            4 if alphabet_mode == "check" else 0)
        if len(payload_back) != expect_len:
            ok = False
        if alphabet_mode == "check":
            if len(payload_back) < 4:
                ok = False
                payload_back = b""
            else:
                body, chk = (payload_back[:-4],
                             payload_back[-4:])
                digest = hashlib.sha256(
                    hashlib.sha256(body).digest()
                    ).digest()
                if chk != digest[:4]:
                    ok = False
                payload_back = body
        if payload_back != payload:
            ok = False
        if len(payload_back) != data_bytes:
            ok = False
        fork = payload_back
        if data_mode == "byte8":
            decoded = [distinct[b] if b < v else None
                       for b in fork]
        elif data_mode == "utf8":
            decoded = fork.decode().splitlines() \
                if fork else []
        elif data_mode == "dictionary":
            sym = fork[dict_bytes:]
            if wlit and n:
                packed = int.from_bytes(sym, "big")
                total_sym_bits = len(sym) * 8
                decoded = []
                for t in range(n):
                    shift = total_sym_bits \
                        - wlit * (t + 1)
                    decoded.append(distinct[
                        (packed >> shift)
                        & ((1 << wlit) - 1)])
            else:
                decoded = []
        else:
            if wlit and n:
                packed = int.from_bytes(fork, "big")
                decoded = []
                for t in range(n):
                    shift = data_bytes * 8 \
                        - wlit * (t + 1)
                    decoded.append(distinct[
                        (packed >> shift)
                        & ((1 << wlit) - 1)])
            else:
                decoded = []
        ok = bool(ok and decoded == seq)
    elements = []
    element_bases = []
    cumulative = 0
    for t, x in enumerate(seq):
        charge = wlit if data_mode in (
            "wlit", "dictionary") else 8
        cumulative += charge
        elements.append(
            (t + 1, 0, "literal", t + 1, 1,
             (x, index[x]), charge, cumulative))
        element_bases.append(charge)
    allocated = [0.0] * n
    if n:
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + header_bits / n
            else:
                allocated[t] = (wlit if data_mode in
                                ("wlit", "dictionary")
                                else 8) \
                    + header_bits / n
    counts = Counter()
    counts["entry"] = 1
    counts["literal"] = n
    per_entry = ((0, n, "pct", data_mode, n,
                  8 * len(header_line),
                  8 * data_bytes, byte_pad,
                  data_bytes),)
    header_vals = (
        header_text, member_name, line_size,
        alphabet_mode, line_size, data_bytes,
        num_lines, len(header_line),
        data_chars, pad_count, byte_pad,
        len(text), data_chars, num_lines,
        litws_count, len(footer_line),
        len(footer_line), len(text), line_size,
        data_mode, len(header_line), byte_pad)
    header_hex = (
        tuple(member_name.encode()),
        tuple(b"-----BEGIN"),
        tuple(str(line_size).encode()),
        tuple(header_text.encode()),
        tuple(footer_text.encode()),
        tuple(b"-----END"))
    fields = (("header", len(header_line)),
              ("data_bytes", data_bytes),
              ("lines", num_lines),
              ("encoded_chars", data_chars),
              ("line_breaks",
               pad_count),
              ("space_count",
               litws_count),
              ("text_bytes", len(text)),
              ("literal_count", lit_count),
              ("escaped_count", esc_count),
              ("plus_count",
               escws_count),
              ("max_line_len", max_line_len),
              ("mean_line_len",
               mean_line_len))
    return {"total": total, "header": header_bits,
            "preamble": header_bits,
            "payload": payload_bits,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": Counter(seq),
            "split": split,
            "chunks": 1,
            "chunk_size": line_size,
            "window": line_size,
            "per_chunk": per_entry,
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits": 8 * data_bytes,
            "packed_bytes": data_bytes,
            "metadata": {"bytes": len(text),
                         "pack": 1,
                         "unpack": 2,
                         "files": 1,
                         "name_bytes":
                             len(member_name)},
            "lit_bits": data_bits,
            "rep_bits": byte_pad,
            "exp_bits": 8 * pad_count,
            "uncomp_bits": 8 * dict_bytes,
            "files": 1,
            "extra_n": 0,
            "archive_blocks": 2,
            "fixed": header_bits,
            "covering_counts": Counter(seq),
            "covered_counts": Counter(),
            "distinct": distinct,
            "check": len(text),
            "check_hex": tuple(
                member_name.encode()),
            "data_bytes": data_bytes,
            "data_padded_bytes":
                data_bytes + pad_count,
            "total_bytes": total // 8
            if container_mode != "data_only"
            else data_bytes,
            "trailer": 0,
            "subtotal_bytes":
                data_bytes + pad_count,
            "archive_pad_bytes": pad_count,
            "archive_block": 2,
            "dict_bytes": dict_bytes,
            "header_vals": header_vals,
            "header_hex": header_hex,
            "trailer_vals": (num_lines,
                             data_chars,
                             pad_count,
                             data_chars),
            "trailer_hex": (
                tuple(footer_line),
                tuple(member_name.encode())),
            "magic": ("-----BEGIN",),
            "namesize": len(member_name),
            "mode": line_size,
            "header_name_padded": len(header_line),
            "trailer_padded": 0,
            "member_name": member_name,
            "end_magic": (0, len(member_name), 0),
            "fields": fields,
            "decode_ok": ok,
            "covered": len(decoded) if ok else 0,
            "consumed": total if ok else 0,
            "trailing": 0,
            "header_block": len(header_line),
            "main_block": len(header_line),
            "file_block": len(header_line),
            "archive_block_bytes":
                len(header_line) + len(footer_line),
            "dir_offset": len(header_line),
            "dir_length": num_lines,
            "offsets": (len(header_line),),
            "header_bytes": header_line,
            "pct_text": text,
            "space_chars": litws_count,
            "pct_data": payload,
            "pct_encoded": encoded}


def _puny_offset(mode):
    if mode == "offset0200":
        return 0x200
    if mode == "basic":
        return 0
    return 0x100


def _puny_mapped(data, mode):
    offset = _puny_offset(mode)
    return "".join(chr(offset + byte)
                   for byte in data)


def _puny_body_raw(data, mode):
    mapped = _puny_mapped(data, mode)
    if mode == "idna":
        try:
            return mapped.encode("idna")
        except UnicodeError:
            return b"ERROR:UnicodeError"
    raw = mapped.encode("punycode")
    if mode == "xn":
        raw = b"xn--" + raw
    elif mode == "upper":
        raw = raw.upper()
    return raw


def _puny_encode_raw(data, mode, line_size, eol):
    raw = _puny_body_raw(data, mode)
    mapped = _puny_mapped(data, mode)
    basic = sum(1 for ch in mapped
                if ord(ch) < 128)
    nonbasic = len(mapped) - basic
    hyphens = raw.count(b"-")
    first_hyphen = raw.find(b"-")
    if line_size:
        lines = [raw[i:i + line_size]
                 for i in range(0, len(raw),
                                line_size)]
    else:
        lines = [raw] if raw else []
    pad_count = len(lines) - 1 if lines else 0
    body = eol.join(lines)
    encoded_chars = len(raw)
    phys = [len(r) for r in lines]
    stats = (basic, nonbasic, hyphens,
             first_hyphen, pad_count,
             encoded_chars,
             max(phys) if phys else 0,
             round(sum(phys) / len(phys), 12)
             if phys else 0.0)
    return body, encoded_chars, stats, lines


def _puny_encode(payload, alphabet_mode,
                 line_size, eol):
    data = payload
    if alphabet_mode == "check":
        digest = hashlib.sha256(
            hashlib.sha256(payload).digest()
            ).digest()
        data = payload + digest[:4]
    return _puny_encode_raw(data, alphabet_mode,
                            line_size, eol)


def _puny_decode_body(body, mode, line_size,
                      eol, line_lens):
    if not body:
        return b"" if not line_lens else None
    contents = []
    pos = 0
    for idx, ln in enumerate(line_lens):
        content = body[pos:pos + ln]
        if len(content) != ln:
            return None
        pos += ln
        contents.append(content)
        if eol:
            if body[pos:pos + len(eol)] != eol:
                return None
            pos += len(eol)
    if pos != len(body):
        return None
    for row in contents:
        if line_size and len(row) > line_size:
            return None
        if mode != "basic" and \
                row[-1:] in (b" ", b"\t"):
            return None
    text = b"".join(contents)
    if any(c >= 128 for c in text):
        return None
    if mode == "idna" and \
            text.startswith(b"ERROR:"):
        return None
    work = text
    if mode == "upper":
        if work != work.upper():
            return None
        work = work.lower()
    elif mode != "basic" and \
            any(65 <= c <= 90 for c in work):
        return None
    if mode in ("xn", "idna"):
        if not work.startswith(b"xn--"):
            return None
        work = work[4:]
    try:
        decoded = work.decode("punycode")
    except (UnicodeError, ValueError):
        return None
    offset = _puny_offset(mode)
    out = bytearray()
    for ch in decoded:
        value = ord(ch) - offset
        if value < 0 or value > 255:
            return None
        out.append(value)
    back = bytes(out)
    again, _c, _s, _l = _puny_encode_raw(
        back, mode, line_size, eol)
    expect = again + (eol if _l else b"")
    if expect != body:
        return None
    return back


def puny_core(seq, line_size=64,
                alphabet_mode="primary",
                padding_mode="primary",
                line_mode="crlf",
                label_mode="primary",
                container_mode="primary",
                data_mode="wlit"):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    if label_mode == "lower":
        member_name = "identifiers"
    elif label_mode == "longer":
        member_name = "IDENTIFIERS DATA"
    else:
        member_name = "IDENTIFIERS"
    dict_bytes = 0
    if data_mode == "byte8":
        data_bits = 8 * n
        data_bytes = n
        payload = bytes(index[x] % 256 for x in seq)
        byte_pad = 0
    elif data_mode == "utf8":
        payload = "".join(
            str(x) + "\n" for x in seq).encode()
        data_bytes = len(payload)
        data_bits = 8 * data_bytes
        byte_pad = 0
    elif data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
        data_bits = n * wlit
        sym_bytes = (data_bits + 7) // 8
        data_bytes = dict_bytes + sym_bytes
        dictionary = b"".join(
            str(x).encode() + b"\n"
            for x in distinct)
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            sym = (packed << (
                sym_bytes * 8 - data_bits)
                ).to_bytes(sym_bytes, "big") \
                if sym_bytes else b""
        else:
            sym = bytes(sym_bytes)
        payload = dictionary + sym
        byte_pad = sym_bytes * 8 - data_bits
    else:
        data_bits = n * wlit
        data_bytes = (data_bits + 7) // 8
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            payload = (packed << (
                data_bytes * 8 - data_bits)
                ).to_bytes(data_bytes, "big") \
                if data_bytes else b""
        else:
            payload = bytes(data_bytes)
        byte_pad = data_bytes * 8 - data_bits
    eol = b"\r\n" if line_mode == "crlf" else b"\n"
    if container_mode == "crlfs_excluded":
        eol = b""
    if label_mode == "lower":
        header_text = (
            f"-----begin {member_name}-----")
        footer_text = (
            f"-----end {member_name}-----")
    else:
        header_text = (
            f"-----BEGIN {member_name}-----")
        footer_text = (
            f"-----END {member_name}-----")
    header_line = header_text.encode() + eol
    footer_line = footer_text.encode() + eol
    encoded, data_chars, stats, lines = \
        _puny_encode(payload, alphabet_mode,
                   line_size, eol)
    (lit_count, esc_count, litws_count,
     escws_count, pad_count, _enc_chars,
     max_line_len, mean_line_len) = stats
    num_lines = len(lines)
    no_frame = container_mode in (
        "no_header_footer",
        "header_footer_excluded")
    frame_head = b"" if no_frame else header_line
    frame_tail = b"" if no_frame else footer_line
    body = encoded + (eol if lines else b"")
    text = frame_head + body + frame_tail
    split = {
        "header": 0 if no_frame else
            8 * len(header_text),
        "header_crlf": 0 if no_frame else
            8 * len(eol),
        "punycode_body_chars":
            8 * (data_chars - litws_count),
        "delimiter_hyphens": 8 * litws_count,
        "line_crlfs":
            8 * len(eol) * pad_count,
        "final_crlf": 8 * len(eol)
            if lines else 0,
        "footer": 0 if no_frame else
            8 * len(footer_text),
        "footer_crlf": 0 if no_frame else
            8 * len(eol)}
    total = sum(split.values())
    assert total == 8 * len(text), (total, text)
    if container_mode == "data_only":
        total = data_bits
        split = {k: 0 for k in split}
    payload_bits = data_bits
    header_bits = total - payload_bits
    ok = True
    decoded = []
    if container_mode == "data_only":
        decoded = list(seq) if data_mode != "byte8" \
            or v <= 256 else []
        ok = decoded == seq
    else:
        raw = text
        if not no_frame:
            if not raw.startswith(header_line):
                ok = False
            raw = raw[len(header_line):]
            if not raw.endswith(footer_line):
                ok = False
            raw = raw[:len(raw) - len(footer_line)] \
                if footer_line else raw
        encoded_back = raw
        if encoded_back != body:
            ok = False
        payload_back = _puny_decode_body(
            encoded_back, alphabet_mode,
            line_size, eol,
            [len(r) for r in lines])
        if payload_back is None:
            ok = False
            payload_back = b""
        expect_len = data_bytes + (
            4 if alphabet_mode == "check" else 0)
        if len(payload_back) != expect_len:
            ok = False
        if alphabet_mode == "check":
            if len(payload_back) < 4:
                ok = False
                payload_back = b""
            else:
                body, chk = (payload_back[:-4],
                             payload_back[-4:])
                digest = hashlib.sha256(
                    hashlib.sha256(body).digest()
                    ).digest()
                if chk != digest[:4]:
                    ok = False
                payload_back = body
        if payload_back != payload:
            ok = False
        if len(payload_back) != data_bytes:
            ok = False
        fork = payload_back
        if data_mode == "byte8":
            decoded = [distinct[b] if b < v else None
                       for b in fork]
        elif data_mode == "utf8":
            decoded = fork.decode().splitlines() \
                if fork else []
        elif data_mode == "dictionary":
            sym = fork[dict_bytes:]
            if wlit and n:
                packed = int.from_bytes(sym, "big")
                total_sym_bits = len(sym) * 8
                decoded = []
                for t in range(n):
                    shift = total_sym_bits \
                        - wlit * (t + 1)
                    _sym = ((packed >> shift)
                        & ((1 << wlit) - 1))
                    decoded.append(
                        distinct[_sym]
                        if _sym < v else None)
            else:
                decoded = []
        else:
            if wlit and n:
                packed = int.from_bytes(fork, "big")
                decoded = []
                for t in range(n):
                    shift = data_bytes * 8 \
                        - wlit * (t + 1)
                    _sym = ((packed >> shift)
                        & ((1 << wlit) - 1))
                    decoded.append(
                        distinct[_sym]
                        if _sym < v else None)
            else:
                decoded = []
        ok = bool(ok and decoded == seq)
    elements = []
    element_bases = []
    cumulative = 0
    for t, x in enumerate(seq):
        charge = wlit if data_mode in (
            "wlit", "dictionary") else 8
        cumulative += charge
        elements.append(
            (t + 1, 0, "literal", t + 1, 1,
             (x, index[x]), charge, cumulative))
        element_bases.append(charge)
    allocated = [0.0] * n
    if n:
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + header_bits / n
            else:
                allocated[t] = (wlit if data_mode in
                                ("wlit", "dictionary")
                                else 8) \
                    + header_bits / n
    counts = Counter()
    counts["entry"] = 1
    counts["literal"] = n
    per_entry = ((0, n, "puny", data_mode, n,
                  8 * len(header_line),
                  8 * data_bytes, byte_pad,
                  data_bytes),)
    header_vals = (
        header_text, member_name, line_size,
        alphabet_mode, line_size, data_bytes,
        num_lines, len(header_line),
        data_chars, pad_count, byte_pad,
        len(text), data_chars, num_lines,
        litws_count, len(footer_line),
        len(footer_line), len(text), line_size,
        data_mode, len(header_line), byte_pad)
    header_hex = (
        tuple(member_name.encode()),
        tuple(b"-----BEGIN"),
        tuple(str(line_size).encode()),
        tuple(header_text.encode()),
        tuple(footer_text.encode()),
        tuple(b"-----END"))
    fields = (("header", len(header_line)),
              ("data_bytes", data_bytes),
              ("lines", num_lines),
              ("encoded_chars", data_chars),
              ("line_breaks",
               pad_count),
              ("delimiter_hyphens",
               litws_count),
              ("text_bytes", len(text)),
              ("basic_count", lit_count),
              ("nonbasic_count", esc_count),
              ("first_hyphen_pos",
               escws_count),
              ("max_line_len", max_line_len),
              ("mean_line_len",
               mean_line_len))
    return {"total": total, "header": header_bits,
            "preamble": header_bits,
            "payload": payload_bits,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": Counter(seq),
            "split": split,
            "chunks": 1,
            "chunk_size": line_size,
            "window": line_size,
            "per_chunk": per_entry,
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits": 8 * data_bytes,
            "packed_bytes": data_bytes,
            "metadata": {"bytes": len(text),
                         "pack": 1,
                         "unpack": 2,
                         "files": 1,
                         "name_bytes":
                             len(member_name)},
            "lit_bits": data_bits,
            "rep_bits": byte_pad,
            "exp_bits": 8 * pad_count,
            "uncomp_bits": 8 * dict_bytes,
            "files": 1,
            "extra_n": 0,
            "archive_blocks": 2,
            "fixed": header_bits,
            "covering_counts": Counter(seq),
            "covered_counts": Counter(),
            "distinct": distinct,
            "check": len(text),
            "check_hex": tuple(
                member_name.encode()),
            "data_bytes": data_bytes,
            "data_padded_bytes":
                data_bytes + pad_count,
            "total_bytes": total // 8
            if container_mode != "data_only"
            else data_bytes,
            "trailer": 0,
            "subtotal_bytes":
                data_bytes + pad_count,
            "archive_pad_bytes": pad_count,
            "archive_block": 2,
            "dict_bytes": dict_bytes,
            "header_vals": header_vals,
            "header_hex": header_hex,
            "trailer_vals": (num_lines,
                             data_chars,
                             pad_count,
                             data_chars),
            "trailer_hex": (
                tuple(footer_line),
                tuple(member_name.encode())),
            "magic": ("-----BEGIN",),
            "namesize": len(member_name),
            "mode": line_size,
            "header_name_padded": len(header_line),
            "trailer_padded": 0,
            "member_name": member_name,
            "end_magic": (0, len(member_name), 0),
            "fields": fields,
            "decode_ok": ok,
            "covered": len(decoded) if ok else 0,
            "consumed": total if ok else 0,
            "trailing": 0,
            "header_block": len(header_line),
            "main_block": len(header_line),
            "file_block": len(header_line),
            "archive_block_bytes":
                len(header_line) + len(footer_line),
            "dir_offset": len(header_line),
            "dir_length": num_lines,
            "offsets": (len(header_line),),
            "header_bytes": header_line,
            "puny_text": text,
            "hyphen_chars": litws_count,
            "puny_data": payload,
            "puny_encoded": encoded}


def _utf7_offset(mode):
    if mode == "offset0200":
        return 0x200
    if mode in ("basic", "optional"):
        return 0
    return 0x100


def _utf7_mapped(data, mode):
    offset = _utf7_offset(mode)
    return "".join(chr(offset + byte)
                   for byte in data)


_UTF7_D = set(
    "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    "abcdefghijklmnopqrstuvwxyz"
    "0123456789'(),-./:? \t\r\n")


def _utf7_direct(ch, mode):
    if mode == "optional":
        return ch in _UTF7_D
    return ch.encode("utf-7") == \
        ch.encode("ascii", "ignore") and \
        ord(ch) < 128


def _utf7_manual(mapped):
    import base64 as _b64
    out = bytearray()
    i = 0
    while i < len(mapped):
        ch = mapped[i]
        if ch == "+":
            out += b"+-"
            i += 1
        elif ch in _UTF7_D:
            out += ch.encode()
            i += 1
        else:
            j = i
            while j < len(mapped) and \
                    mapped[j] not in _UTF7_D \
                    and mapped[j] != "+":
                j += 1
            raw = mapped[i:j].encode(
                "utf-16-be")
            out += b"+" + _b64.b64encode(
                raw).rstrip(b"=") + b"-"
            i = j
    return bytes(out)


def _utf7_body_raw(data, mode):
    mapped = _utf7_mapped(data, mode)
    if mode == "optional":
        return _utf7_manual(mapped)
    raw = mapped.encode("utf-7")
    if mode == "imap":
        raw = raw.replace(b"/", b",")
    return raw


def _utf7_scan(raw, mode):
    alpha = set(
        b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"
        b"abcdefghijklmnopqrstuvwxyz"
        b"0123456789+")
    alpha.add(44 if mode == "imap" else 47)
    starts, terms = [], []
    i = 0
    while i < len(raw):
        if raw[i] == 43:
            starts.append(i)
            if raw[i + 1:i + 2] == b"-":
                terms.append(i + 1)
                i += 2
                continue
            j = i + 1
            while j < len(raw) and \
                    raw[j] in alpha and \
                    raw[j] != 43:
                j += 1
            if raw[j:j + 1] == b"-":
                terms.append(j)
                j += 1
            i = j
        else:
            i += 1
    return starts, terms


def _utf7_encode_raw(data, mode, line_size, eol):
    raw = _utf7_body_raw(data, mode)
    mapped = _utf7_mapped(data, mode)
    direct = sum(1 for ch in mapped
                 if _utf7_direct(ch, mode))
    shifted = len(mapped) - direct
    starts, terms = _utf7_scan(raw, mode)
    if line_size:
        lines = [raw[i:i + line_size]
                 for i in range(0, len(raw),
                                line_size)]
    else:
        lines = [raw] if raw else []
    pad_count = len(lines) - 1 if lines else 0
    body = eol.join(lines)
    encoded_chars = len(raw)
    phys = [len(r) for r in lines]
    stats = (direct, shifted, len(starts),
             starts[0] if starts else -1,
             pad_count, encoded_chars,
             max(phys) if phys else 0,
             round(sum(phys) / len(phys), 12)
             if phys else 0.0,
             len(terms), tuple(starts),
             tuple(terms))
    return body, encoded_chars, stats, lines


def _utf7_encode(payload, alphabet_mode,
                 line_size, eol):
    data = payload
    if alphabet_mode == "check":
        digest = hashlib.sha256(
            hashlib.sha256(payload).digest()
            ).digest()
        data = payload + digest[:4]
    return _utf7_encode_raw(data, alphabet_mode,
                            line_size, eol)


def _utf7_decode_body(body, mode, line_size,
                      eol, line_lens):
    if not body:
        return b"" if not line_lens else None
    contents = []
    pos = 0
    for idx, ln in enumerate(line_lens):
        content = body[pos:pos + ln]
        if len(content) != ln:
            return None
        pos += ln
        contents.append(content)
        if eol:
            if body[pos:pos + len(eol)] != eol:
                return None
            pos += len(eol)
    if pos != len(body):
        return None
    for row in contents:
        if line_size and len(row) > line_size:
            return None
        if mode not in ("basic", "optional") and \
                row[-1:] in (b" ", b"\t"):
            return None
    text = b"".join(contents)
    if any(c >= 128 for c in text):
        return None
    work = text
    if mode == "imap":
        if b"/" in work:
            return None
        work = work.replace(b",", b"/")
    try:
        decoded = work.decode("utf-7")
    except (UnicodeError, ValueError):
        return None
    offset = _utf7_offset(mode)
    out = bytearray()
    for ch in decoded:
        value = ord(ch) - offset
        if value < 0 or value > 255:
            return None
        out.append(value)
    back = bytes(out)
    again, _c, _s, _l = _utf7_encode_raw(
        back, mode, line_size, eol)
    expect = again + (eol if _l else b"")
    if expect != body:
        return None
    return back


def utf7_core(seq, line_size=64,
                alphabet_mode="primary",
                padding_mode="primary",
                line_mode="crlf",
                label_mode="primary",
                container_mode="primary",
                data_mode="wlit"):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    if label_mode == "lower":
        member_name = "identifiers"
    elif label_mode == "longer":
        member_name = "IDENTIFIERS DATA"
    else:
        member_name = "IDENTIFIERS"
    dict_bytes = 0
    if data_mode == "byte8":
        data_bits = 8 * n
        data_bytes = n
        payload = bytes(index[x] % 256 for x in seq)
        byte_pad = 0
    elif data_mode == "utf8":
        payload = "".join(
            str(x) + "\n" for x in seq).encode()
        data_bytes = len(payload)
        data_bits = 8 * data_bytes
        byte_pad = 0
    elif data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
        data_bits = n * wlit
        sym_bytes = (data_bits + 7) // 8
        data_bytes = dict_bytes + sym_bytes
        dictionary = b"".join(
            str(x).encode() + b"\n"
            for x in distinct)
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            sym = (packed << (
                sym_bytes * 8 - data_bits)
                ).to_bytes(sym_bytes, "big") \
                if sym_bytes else b""
        else:
            sym = bytes(sym_bytes)
        payload = dictionary + sym
        byte_pad = sym_bytes * 8 - data_bits
    else:
        data_bits = n * wlit
        data_bytes = (data_bits + 7) // 8
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            payload = (packed << (
                data_bytes * 8 - data_bits)
                ).to_bytes(data_bytes, "big") \
                if data_bytes else b""
        else:
            payload = bytes(data_bytes)
        byte_pad = data_bytes * 8 - data_bits
    eol = b"\r\n" if line_mode == "crlf" else b"\n"
    if container_mode == "crlfs_excluded":
        eol = b""
    if label_mode == "lower":
        header_text = (
            f"-----begin {member_name}-----")
        footer_text = (
            f"-----end {member_name}-----")
    else:
        header_text = (
            f"-----BEGIN {member_name}-----")
        footer_text = (
            f"-----END {member_name}-----")
    header_line = header_text.encode() + eol
    footer_line = footer_text.encode() + eol
    encoded, data_chars, stats, lines = \
        _utf7_encode(payload, alphabet_mode,
                   line_size, eol)
    (lit_count, esc_count, litws_count,
     escws_count, pad_count, _enc_chars,
     max_line_len, mean_line_len,
     term_count, start_pos, term_pos) = stats
    num_lines = len(lines)
    no_frame = container_mode in (
        "no_header_footer",
        "header_footer_excluded")
    frame_head = b"" if no_frame else header_line
    frame_tail = b"" if no_frame else footer_line
    body = encoded + (eol if lines else b"")
    text = frame_head + body + frame_tail
    split = {
        "header": 0 if no_frame else
            8 * len(header_text),
        "header_crlf": 0 if no_frame else
            8 * len(eol),
        "utf7_body_chars":
            8 * (data_chars - litws_count
                 - term_count),
        "shift_starts": 8 * litws_count,
        "shift_terminators": 8 * term_count,
        "line_crlfs":
            8 * len(eol) * pad_count,
        "final_crlf": 8 * len(eol)
            if lines else 0,
        "footer": 0 if no_frame else
            8 * len(footer_text),
        "footer_crlf": 0 if no_frame else
            8 * len(eol)}
    total = sum(split.values())
    assert total == 8 * len(text), (total, text)
    if container_mode == "data_only":
        total = data_bits
        split = {k: 0 for k in split}
    payload_bits = data_bits
    header_bits = total - payload_bits
    ok = True
    decoded = []
    if container_mode == "data_only":
        decoded = list(seq) if data_mode != "byte8" \
            or v <= 256 else []
        ok = decoded == seq
    else:
        raw = text
        if not no_frame:
            if not raw.startswith(header_line):
                ok = False
            raw = raw[len(header_line):]
            if not raw.endswith(footer_line):
                ok = False
            raw = raw[:len(raw) - len(footer_line)] \
                if footer_line else raw
        encoded_back = raw
        if encoded_back != body:
            ok = False
        payload_back = _utf7_decode_body(
            encoded_back, alphabet_mode,
            line_size, eol,
            [len(r) for r in lines])
        if payload_back is None:
            ok = False
            payload_back = b""
        expect_len = data_bytes + (
            4 if alphabet_mode == "check" else 0)
        if len(payload_back) != expect_len:
            ok = False
        if alphabet_mode == "check":
            if len(payload_back) < 4:
                ok = False
                payload_back = b""
            else:
                body, chk = (payload_back[:-4],
                             payload_back[-4:])
                digest = hashlib.sha256(
                    hashlib.sha256(body).digest()
                    ).digest()
                if chk != digest[:4]:
                    ok = False
                payload_back = body
        if payload_back != payload:
            ok = False
        if len(payload_back) != data_bytes:
            ok = False
        fork = payload_back
        if data_mode == "byte8":
            decoded = [distinct[b] if b < v else None
                       for b in fork]
        elif data_mode == "utf8":
            decoded = fork.decode().splitlines() \
                if fork else []
        elif data_mode == "dictionary":
            sym = fork[dict_bytes:]
            if wlit and n:
                packed = int.from_bytes(sym, "big")
                total_sym_bits = len(sym) * 8
                decoded = []
                for t in range(n):
                    shift = total_sym_bits \
                        - wlit * (t + 1)
                    _sym = ((packed >> shift)
                        & ((1 << wlit) - 1))
                    decoded.append(
                        distinct[_sym]
                        if _sym < v else None)
            else:
                decoded = []
        else:
            if wlit and n:
                packed = int.from_bytes(fork, "big")
                decoded = []
                for t in range(n):
                    shift = data_bytes * 8 \
                        - wlit * (t + 1)
                    _sym = ((packed >> shift)
                        & ((1 << wlit) - 1))
                    decoded.append(
                        distinct[_sym]
                        if _sym < v else None)
            else:
                decoded = []
        ok = bool(ok and decoded == seq)
    elements = []
    element_bases = []
    cumulative = 0
    for t, x in enumerate(seq):
        charge = wlit if data_mode in (
            "wlit", "dictionary") else 8
        cumulative += charge
        elements.append(
            (t + 1, 0, "literal", t + 1, 1,
             (x, index[x]), charge, cumulative))
        element_bases.append(charge)
    allocated = [0.0] * n
    if n:
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + header_bits / n
            else:
                allocated[t] = (wlit if data_mode in
                                ("wlit", "dictionary")
                                else 8) \
                    + header_bits / n
    counts = Counter()
    counts["entry"] = 1
    counts["literal"] = n
    per_entry = ((0, n, "utf7", data_mode, n,
                  8 * len(header_line),
                  8 * data_bytes, byte_pad,
                  data_bytes),)
    header_vals = (
        header_text, member_name, line_size,
        alphabet_mode, line_size, data_bytes,
        num_lines, len(header_line),
        data_chars, pad_count, byte_pad,
        len(text), data_chars, num_lines,
        litws_count, len(footer_line),
        len(footer_line), len(text), line_size,
        data_mode, len(header_line), byte_pad)
    header_hex = (
        tuple(member_name.encode()),
        tuple(b"-----BEGIN"),
        tuple(str(line_size).encode()),
        tuple(header_text.encode()),
        tuple(footer_text.encode()),
        tuple(b"-----END"))
    fields = (("header", len(header_line)),
              ("data_bytes", data_bytes),
              ("lines", num_lines),
              ("encoded_chars", data_chars),
              ("line_breaks",
               pad_count),
              ("shift_starts",
               litws_count),
              ("text_bytes", len(text)),
              ("direct_count", lit_count),
              ("shifted_count", esc_count),
              ("first_shift_pos",
               escws_count),
              ("max_line_len", max_line_len),
              ("mean_line_len",
               mean_line_len),
              ("shift_terminators",
               term_count),
              ("shift_start_positions",
               start_pos),
              ("shift_terminator_positions",
               term_pos))
    return {"total": total, "header": header_bits,
            "preamble": header_bits,
            "payload": payload_bits,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": Counter(seq),
            "split": split,
            "chunks": 1,
            "chunk_size": line_size,
            "window": line_size,
            "per_chunk": per_entry,
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits": 8 * data_bytes,
            "packed_bytes": data_bytes,
            "metadata": {"bytes": len(text),
                         "pack": 1,
                         "unpack": 2,
                         "files": 1,
                         "name_bytes":
                             len(member_name)},
            "lit_bits": data_bits,
            "rep_bits": byte_pad,
            "exp_bits": 8 * pad_count,
            "uncomp_bits": 8 * dict_bytes,
            "files": 1,
            "extra_n": 0,
            "archive_blocks": 2,
            "fixed": header_bits,
            "covering_counts": Counter(seq),
            "covered_counts": Counter(),
            "distinct": distinct,
            "check": len(text),
            "check_hex": tuple(
                member_name.encode()),
            "data_bytes": data_bytes,
            "data_padded_bytes":
                data_bytes + pad_count,
            "total_bytes": total // 8
            if container_mode != "data_only"
            else data_bytes,
            "trailer": 0,
            "subtotal_bytes":
                data_bytes + pad_count,
            "archive_pad_bytes": pad_count,
            "archive_block": 2,
            "dict_bytes": dict_bytes,
            "header_vals": header_vals,
            "header_hex": header_hex,
            "trailer_vals": (num_lines,
                             data_chars,
                             pad_count,
                             data_chars),
            "trailer_hex": (
                tuple(footer_line),
                tuple(member_name.encode())),
            "magic": ("-----BEGIN",),
            "namesize": len(member_name),
            "mode": line_size,
            "header_name_padded": len(header_line),
            "trailer_padded": 0,
            "member_name": member_name,
            "end_magic": (0, len(member_name), 0),
            "fields": fields,
            "decode_ok": ok,
            "covered": len(decoded) if ok else 0,
            "consumed": total if ok else 0,
            "trailing": 0,
            "header_block": len(header_line),
            "main_block": len(header_line),
            "file_block": len(header_line),
            "archive_block_bytes":
                len(header_line) + len(footer_line),
            "dir_offset": len(header_line),
            "dir_length": num_lines,
            "offsets": (len(header_line),),
            "header_bytes": header_line,
            "utf7_text": text,
            "shift_chars": litws_count,
            "utf7_data": payload,
            "utf7_encoded": encoded}



def _uesc_offset(mode):
    if mode == "offset0200":
        return 0x200
    if mode in ("xesc", "chrprint"):
        return 0
    return 0x100


def _uesc_escape(byte, mode):
    if mode == "lower":
        return "\\u%04x" % (0x100 + byte)
    if mode == "bigU":
        return "\\U%08X" % (0x100 + byte)
    if mode == "xesc":
        return "\\x%02X" % byte
    if mode == "html":
        return "&#x%03X;" % (0x100 + byte)
    if mode == "offset0200":
        return "\\u%04X" % (0x200 + byte)
    if mode == "chrprint":
        if 0x20 <= byte <= 0x7E and byte != 0x5C:
            return chr(byte)
        return "\\u%04X" % byte
    return "\\u%04X" % (0x100 + byte)


def _uesc_body_raw(data, mode):
    return "".join(
        _uesc_escape(byte, mode)
        for byte in data).encode("ascii")


def _uesc_scan(raw, mode):
    # returns backslash,u,escape,first,hex,dist,other
    hexset = set(b"0123456789ABCDEFabcdef")
    # classify hex digits only inside escapes
    dist = [0] * 16
    esc = 0
    first = -1
    hex_count = 0
    i = 0
    if mode == "html":
        pat = re.compile(rb"&#x([0-9A-F]{3});")
    elif mode == "bigU":
        pat = re.compile(rb"\\U([0-9A-F]{8})")
    elif mode == "xesc":
        pat = re.compile(rb"\\x([0-9A-F]{2})")
    elif mode == "lower":
        pat = re.compile(rb"\\u([0-9a-f]{4})")
    else:
        pat = re.compile(rb"\\u([0-9A-F]{4})")
    while i < len(raw):
        m = pat.match(raw, i)
        if m:
            if first < 0:
                first = i
            esc += 1
            for c in m.group(1):
                hex_count += 1
                dist[int(chr(c), 16)] += 1
            i = m.end()
        else:
            i += 1
    backslash = raw.count(92)
    u_count = raw.count(117) + raw.count(85)
    # u_count in primary is escape count; chrprint
    # literal u is other, adjust below
    if mode == "chrprint":
        u_count = esc
    elif mode in ("xesc", "html"):
        u_count = 0
    other = len(raw) - backslash - u_count \
        - hex_count
    return (backslash, u_count, esc, first,
            hex_count, tuple(dist), other)


def _uesc_encode_raw(data, mode, line_size, eol):
    raw = _uesc_body_raw(data, mode)
    (backslash, u_count, esc, first,
     hex_count, dist, other) = _uesc_scan(raw, mode)
    if line_size:
        lines = [raw[i:i + line_size]
                 for i in range(0, len(raw),
                                line_size)]
    else:
        lines = [raw] if raw else []
    pad_count = len(lines) - 1 if lines else 0
    body = eol.join(lines)
    encoded_chars = len(raw)
    phys = [len(r) for r in lines]
    stats = (backslash, u_count, esc, first,
             pad_count, encoded_chars,
             max(phys) if phys else 0,
             round(sum(phys) / len(phys), 12)
             if phys else 0.0,
             hex_count, dist, other)
    return body, encoded_chars, stats, lines


def _uesc_encode(payload, alphabet_mode,
                 line_size, eol):
    data = payload
    if alphabet_mode == "check":
        digest = hashlib.sha256(
            hashlib.sha256(payload).digest()
            ).digest()
        data = payload + digest[:4]
    return _uesc_encode_raw(data, alphabet_mode,
                            line_size, eol)


def _uesc_decode_body(body, mode, line_size,
                      eol, line_lens):
    if not body:
        return b"" if not line_lens else None
    contents = []
    pos = 0
    for idx, ln in enumerate(line_lens):
        content = body[pos:pos + ln]
        if len(content) != ln:
            return None
        pos += ln
        contents.append(content)
        if eol:
            if body[pos:pos + len(eol)] != eol:
                return None
            pos += len(eol)
    if pos != len(body):
        return None
    for row in contents:
        if line_size and len(row) > line_size:
            return None
        if mode != "chrprint" and \
                row[-1:] in (b" ", b"\t"):
            return None
    text = b"".join(contents)
    if any(c >= 128 for c in text):
        return None
    out = bytearray()
    i = 0
    if mode == "html":
        pat = re.compile(rb"&#x([0-9A-F]{3});")
        offset = 0x100
    elif mode == "bigU":
        pat = re.compile(rb"\\U([0-9A-F]{8})")
        offset = 0x100
    elif mode == "xesc":
        pat = re.compile(rb"\\x([0-9A-F]{2})")
        offset = 0
    elif mode == "lower":
        pat = re.compile(rb"\\u([0-9a-f]{4})")
        offset = 0x100
    elif mode == "offset0200":
        pat = re.compile(rb"\\u([0-9A-F]{4})")
        offset = 0x200
    elif mode == "chrprint":
        pat = re.compile(rb"\\u([0-9A-F]{4})")
        offset = 0
    else:
        pat = re.compile(rb"\\u([0-9A-F]{4})")
        offset = 0x100
    while i < len(text):
        m = pat.match(text, i)
        if m:
            value = int(m.group(1), 16) - offset
            if value < 0 or value > 255:
                return None
            if mode == "chrprint" and \
                    0x20 <= value <= 0x7E and \
                    value != 0x5C:
                return None
            out.append(value)
            i = m.end()
        elif mode == "chrprint":
            c = text[i]
            if not (0x20 <= c <= 0x7E) or c == 0x5C:
                return None
            out.append(c)
            i += 1
        else:
            return None
    back = bytes(out)
    again, _c, _s, _l = _uesc_encode_raw(
        back, mode, line_size, eol)
    expect = again + (eol if _l else b"")
    if expect != body:
        return None
    return back


def uesc_core(seq, line_size=64,
                alphabet_mode="primary",
                padding_mode="primary",
                line_mode="crlf",
                label_mode="primary",
                container_mode="primary",
                data_mode="wlit"):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    if label_mode == "lower":
        member_name = "identifiers"
    elif label_mode == "longer":
        member_name = "IDENTIFIERS DATA"
    else:
        member_name = "IDENTIFIERS"
    dict_bytes = 0
    if data_mode == "byte8":
        data_bits = 8 * n
        data_bytes = n
        payload = bytes(index[x] % 256 for x in seq)
        byte_pad = 0
    elif data_mode == "utf8":
        payload = "".join(
            str(x) + "\n" for x in seq).encode()
        data_bytes = len(payload)
        data_bits = 8 * data_bytes
        byte_pad = 0
    elif data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
        data_bits = n * wlit
        sym_bytes = (data_bits + 7) // 8
        data_bytes = dict_bytes + sym_bytes
        dictionary = b"".join(
            str(x).encode() + b"\n"
            for x in distinct)
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            sym = (packed << (
                sym_bytes * 8 - data_bits)
                ).to_bytes(sym_bytes, "big") \
                if sym_bytes else b""
        else:
            sym = bytes(sym_bytes)
        payload = dictionary + sym
        byte_pad = sym_bytes * 8 - data_bits
    else:
        data_bits = n * wlit
        data_bytes = (data_bits + 7) // 8
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            payload = (packed << (
                data_bytes * 8 - data_bits)
                ).to_bytes(data_bytes, "big") \
                if data_bytes else b""
        else:
            payload = bytes(data_bytes)
        byte_pad = data_bytes * 8 - data_bits
    eol = b"\r\n" if line_mode == "crlf" else b"\n"
    if container_mode == "crlfs_excluded":
        eol = b""
    if label_mode == "lower":
        header_text = (
            f"-----begin {member_name}-----")
        footer_text = (
            f"-----end {member_name}-----")
    else:
        header_text = (
            f"-----BEGIN {member_name}-----")
        footer_text = (
            f"-----END {member_name}-----")
    header_line = header_text.encode() + eol
    footer_line = footer_text.encode() + eol
    encoded, data_chars, stats, lines = \
        _uesc_encode(payload, alphabet_mode,
                   line_size, eol)
    (lit_count, esc_count, litws_count,
     escws_count, pad_count, _enc_chars,
     max_line_len, mean_line_len,
     term_count, start_pos, term_pos) = stats
    num_lines = len(lines)
    no_frame = container_mode in (
        "no_header_footer",
        "header_footer_excluded")
    frame_head = b"" if no_frame else header_line
    frame_tail = b"" if no_frame else footer_line
    body = encoded + (eol if lines else b"")
    text = frame_head + body + frame_tail
    split = {
        "header": 0 if no_frame else
            8 * len(header_text),
        "header_crlf": 0 if no_frame else
            8 * len(eol),
        "backslash_chars": 8 * lit_count,
        "u_chars": 8 * esc_count,
        "hex_digit_chars": 8 * term_count,
        "other_body_chars": 8 * term_pos,
        "line_crlfs":
            8 * len(eol) * pad_count,
        "final_crlf": 8 * len(eol)
            if lines else 0,
        "footer": 0 if no_frame else
            8 * len(footer_text),
        "footer_crlf": 0 if no_frame else
            8 * len(eol)}
    total = sum(split.values())
    assert total == 8 * len(text), (total, text)
    if container_mode == "data_only":
        total = data_bits
        split = {k: 0 for k in split}
    payload_bits = data_bits
    header_bits = total - payload_bits
    ok = True
    decoded = []
    if container_mode == "data_only":
        decoded = list(seq) if data_mode != "byte8" \
            or v <= 256 else []
        ok = decoded == seq
    else:
        raw = text
        if not no_frame:
            if not raw.startswith(header_line):
                ok = False
            raw = raw[len(header_line):]
            if not raw.endswith(footer_line):
                ok = False
            raw = raw[:len(raw) - len(footer_line)] \
                if footer_line else raw
        encoded_back = raw
        if encoded_back != body:
            ok = False
        payload_back = _uesc_decode_body(
            encoded_back, alphabet_mode,
            line_size, eol,
            [len(r) for r in lines])
        if payload_back is None:
            ok = False
            payload_back = b""
        expect_len = data_bytes + (
            4 if alphabet_mode == "check" else 0)
        if len(payload_back) != expect_len:
            ok = False
        if alphabet_mode == "check":
            if len(payload_back) < 4:
                ok = False
                payload_back = b""
            else:
                body, chk = (payload_back[:-4],
                             payload_back[-4:])
                digest = hashlib.sha256(
                    hashlib.sha256(body).digest()
                    ).digest()
                if chk != digest[:4]:
                    ok = False
                payload_back = body
        if payload_back != payload:
            ok = False
        if len(payload_back) != data_bytes:
            ok = False
        fork = payload_back
        if data_mode == "byte8":
            decoded = [distinct[b] if b < v else None
                       for b in fork]
        elif data_mode == "utf8":
            decoded = fork.decode().splitlines() \
                if fork else []
        elif data_mode == "dictionary":
            sym = fork[dict_bytes:]
            if wlit and n:
                packed = int.from_bytes(sym, "big")
                total_sym_bits = len(sym) * 8
                decoded = []
                for t in range(n):
                    shift = total_sym_bits \
                        - wlit * (t + 1)
                    _sym = ((packed >> shift)
                        & ((1 << wlit) - 1))
                    decoded.append(
                        distinct[_sym]
                        if _sym < v else None)
            else:
                decoded = []
        else:
            if wlit and n:
                packed = int.from_bytes(fork, "big")
                decoded = []
                for t in range(n):
                    shift = data_bytes * 8 \
                        - wlit * (t + 1)
                    _sym = ((packed >> shift)
                        & ((1 << wlit) - 1))
                    decoded.append(
                        distinct[_sym]
                        if _sym < v else None)
            else:
                decoded = []
        ok = bool(ok and decoded == seq)
    elements = []
    element_bases = []
    cumulative = 0
    for t, x in enumerate(seq):
        charge = wlit if data_mode in (
            "wlit", "dictionary") else 8
        cumulative += charge
        elements.append(
            (t + 1, 0, "literal", t + 1, 1,
             (x, index[x]), charge, cumulative))
        element_bases.append(charge)
    allocated = [0.0] * n
    if n:
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + header_bits / n
            else:
                allocated[t] = (wlit if data_mode in
                                ("wlit", "dictionary")
                                else 8) \
                    + header_bits / n
    counts = Counter()
    counts["entry"] = 1
    counts["literal"] = n
    per_entry = ((0, n, "uesc", data_mode, n,
                  8 * len(header_line),
                  8 * data_bytes, byte_pad,
                  data_bytes),)
    header_vals = (
        header_text, member_name, line_size,
        alphabet_mode, line_size, data_bytes,
        num_lines, len(header_line),
        data_chars, pad_count, byte_pad,
        len(text), data_chars, num_lines,
        litws_count, len(footer_line),
        len(footer_line), len(text), line_size,
        data_mode, len(header_line), byte_pad)
    header_hex = (
        tuple(member_name.encode()),
        tuple(b"-----BEGIN"),
        tuple(str(line_size).encode()),
        tuple(header_text.encode()),
        tuple(footer_text.encode()),
        tuple(b"-----END"))
    fields = (("header", len(header_line)),
              ("data_bytes", data_bytes),
              ("lines", num_lines),
              ("encoded_chars", data_chars),
              ("line_breaks",
               pad_count),
              ("escape_count",
               litws_count),
              ("text_bytes", len(text)),
              ("backslash_count", lit_count),
              ("u_count", esc_count),
              ("first_escape_pos",
               escws_count),
              ("max_line_len", max_line_len),
              ("mean_line_len",
               mean_line_len),
              ("hex_digit_count",
               term_count),
              ("hex_digit_distribution",
               start_pos),
              ("other_body_chars",
               term_pos))
    return {"total": total, "header": header_bits,
            "preamble": header_bits,
            "payload": payload_bits,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": Counter(seq),
            "split": split,
            "chunks": 1,
            "chunk_size": line_size,
            "window": line_size,
            "per_chunk": per_entry,
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits": 8 * data_bytes,
            "packed_bytes": data_bytes,
            "metadata": {"bytes": len(text),
                         "pack": 1,
                         "unpack": 2,
                         "files": 1,
                         "name_bytes":
                             len(member_name)},
            "lit_bits": data_bits,
            "rep_bits": byte_pad,
            "exp_bits": 8 * pad_count,
            "uncomp_bits": 8 * dict_bytes,
            "files": 1,
            "extra_n": 0,
            "archive_blocks": 2,
            "fixed": header_bits,
            "covering_counts": Counter(seq),
            "covered_counts": Counter(),
            "distinct": distinct,
            "check": len(text),
            "check_hex": tuple(
                member_name.encode()),
            "data_bytes": data_bytes,
            "data_padded_bytes":
                data_bytes + pad_count,
            "total_bytes": total // 8
            if container_mode != "data_only"
            else data_bytes,
            "trailer": 0,
            "subtotal_bytes":
                data_bytes + pad_count,
            "archive_pad_bytes": pad_count,
            "archive_block": 2,
            "dict_bytes": dict_bytes,
            "header_vals": header_vals,
            "header_hex": header_hex,
            "trailer_vals": (num_lines,
                             data_chars,
                             pad_count,
                             data_chars),
            "trailer_hex": (
                tuple(footer_line),
                tuple(member_name.encode())),
            "magic": ("-----BEGIN",),
            "namesize": len(member_name),
            "mode": line_size,
            "header_name_padded": len(header_line),
            "trailer_padded": 0,
            "member_name": member_name,
            "end_magic": (0, len(member_name), 0),
            "fields": fields,
            "decode_ok": ok,
            "covered": len(decoded) if ok else 0,
            "consumed": total if ok else 0,
            "trailing": 0,
            "header_block": len(header_line),
            "main_block": len(header_line),
            "file_block": len(header_line),
            "archive_block_bytes":
                len(header_line) + len(footer_line),
            "dir_offset": len(header_line),
            "dir_length": num_lines,
            "offsets": (len(header_line),),
            "header_bytes": header_line,
            "uesc_text": text,
            "escape_chars": litws_count,
            "uesc_data": payload,
            "uesc_encoded": encoded}



def _hent_escape(byte, mode):
    if mode == "lower":
        return "&#x%03x;" % (0x100 + byte)
    if mode == "decimal":
        return "&#%d;" % (0x100 + byte)
    if mode == "hex4":
        return "&#x%04X;" % (0x100 + byte)
    if mode == "minimal":
        return "&#x%X;" % (0x100 + byte)
    if mode == "named":
        from html.entities import codepoint2name
        name = codepoint2name.get(0x100 + byte)
        if name:
            return "&%s;" % name
        return "&#x%03X;" % (0x100 + byte)
    if mode == "uesc":
        return "\\u%04X" % (0x100 + byte)
    if mode == "css":
        return "\\%03X " % (0x100 + byte)
    if mode == "xesc":
        return "\\x%02X" % byte
    if mode == "offset0200":
        return "&#x%03X;" % (0x200 + byte)
    if mode == "chrprint":
        named = {38: "&amp;", 60: "&lt;",
                 62: "&gt;", 34: "&quot;",
                 39: "&apos;"}
        if byte in named:
            return named[byte]
        if 0x20 <= byte <= 0x7E:
            return chr(byte)
        return "&#x%03X;" % (0x100 + byte)
    return "&#x%03X;" % (0x100 + byte)


def _hent_body_raw(data, mode):
    return "".join(
        _hent_escape(byte, mode)
        for byte in data).encode("ascii")


def _hent_pattern(mode):
    if mode == "lower":
        return re.compile(rb"&#x([0-9a-f]{3});")
    if mode == "decimal":
        return re.compile(rb"&#([0-9]{3});")
    if mode == "hex4":
        return re.compile(rb"&#x([0-9A-F]{4});")
    if mode == "named":
        return re.compile(
            rb"&(?:#x([0-9A-F]{3})"
            rb"|([A-Za-z][A-Za-z0-9]+));")
    if mode == "uesc":
        return re.compile(rb"\\u([0-9A-F]{4})")
    if mode == "css":
        return re.compile(rb"\\([0-9A-F]{3}) ")
    if mode == "xesc":
        return re.compile(rb"\\x([0-9A-F]{2})")
    if mode == "chrprint":
        return re.compile(
            rb"&(?:(amp|lt|gt|quot|apos)"
            rb"|#x([0-9A-F]{3}));")
    return re.compile(rb"&#x([0-9A-F]{3});")


def _hent_scan(raw, mode):
    # amp,hash,entity,first,hex,dist,other,x,semi
    dist = [0] * 16
    ent = 0
    first = -1
    hex_count = 0
    amp = 0
    hash_count = 0
    x_count = 0
    semi = 0
    pat = _hent_pattern(mode)
    i = 0
    while i < len(raw):
        m = pat.match(raw, i)
        if m:
            if first < 0:
                first = i
            ent += 1
            token = m.group(0)
            amp += token.count(38)
            hash_count += token.count(35)
            semi += token.count(59)
            digits = None
            for group in m.groups():
                if group is not None and \
                        group not in (b"amp", b"lt",
                                      b"gt", b"quot",
                                      b"apos") and \
                        all(c in b"0123456789"
                            b"ABCDEFabcdef"
                            for c in group):
                    digits = group
            if digits is not None:
                if mode not in ("uesc", "css",
                                "xesc"):
                    x_count += 1
                for c in digits:
                    hex_count += 1
                    dist[int(chr(c), 16)] += 1
            i = m.end()
        else:
            i += 1
    other = len(raw) - amp - hash_count \
        - x_count - hex_count - semi
    return (amp, hash_count, ent, first,
            hex_count, tuple(dist), other,
            x_count, semi)


def _hent_encode_raw(data, mode, line_size, eol):
    raw = _hent_body_raw(data, mode)
    (amp, hash_count, ent, first,
     hex_count, dist, other,
     x_count, semi) = _hent_scan(raw, mode)
    if line_size:
        lines = [raw[i:i + line_size]
                 for i in range(0, len(raw),
                                line_size)]
    else:
        lines = [raw] if raw else []
    pad_count = len(lines) - 1 if lines else 0
    body = eol.join(lines)
    encoded_chars = len(raw)
    phys = [len(r) for r in lines]
    stats = (amp, hash_count, ent, first,
             pad_count, encoded_chars,
             max(phys) if phys else 0,
             round(sum(phys) / len(phys), 12)
             if phys else 0.0,
             hex_count, dist, other,
             x_count, semi)
    return body, encoded_chars, stats, lines


def _hent_encode(payload, alphabet_mode,
                 line_size, eol):
    data = payload
    if alphabet_mode == "check":
        digest = hashlib.sha256(
            hashlib.sha256(payload).digest()
            ).digest()
        data = payload + digest[:4]
    return _hent_encode_raw(data, alphabet_mode,
                            line_size, eol)


def _hent_decode_body(body, mode, line_size,
                      eol, line_lens):
    if not body:
        return b"" if not line_lens else None
    contents = []
    pos = 0
    for idx, ln in enumerate(line_lens):
        content = body[pos:pos + ln]
        if len(content) != ln:
            return None
        pos += ln
        contents.append(content)
        if eol:
            if body[pos:pos + len(eol)] != eol:
                return None
            pos += len(eol)
    if pos != len(body):
        return None
    for row in contents:
        if line_size and len(row) > line_size:
            return None
        if mode not in ("chrprint", "css") and \
                row[-1:] in (b" ", b"\t"):
            return None
    text = b"".join(contents)
    if any(c >= 128 for c in text):
        return None
    out = bytearray()
    i = 0
    pat = _hent_pattern(mode)
    while i < len(text):
        m = pat.match(text, i)
        if m:
            if mode == "named" and \
                    m.group(2) is not None:
                from html.entities import \
                    name2codepoint
                cp = name2codepoint.get(
                    m.group(2).decode("ascii"))
                if cp is None:
                    return None
                value = cp - 0x100
            elif mode == "chrprint" and \
                    m.group(1) is not None:
                value = {b"amp": 38, b"lt": 60,
                         b"gt": 62, b"quot": 34,
                         b"apos": 39}[m.group(1)]
            elif mode == "decimal":
                value = int(m.group(1), 10) - 0x100
            elif mode == "offset0200":
                value = int(m.group(1), 16) - 0x200
            elif mode == "xesc":
                value = int(m.group(1), 16)
            elif mode == "chrprint":
                value = int(m.group(2), 16) - 0x100
            else:
                value = int(m.group(1), 16) - 0x100
            if value < 0 or value > 255:
                return None
            out.append(value)
            i = m.end()
        elif mode == "chrprint":
            c = text[i]
            if not (0x20 <= c <= 0x7E) or \
                    c in (38, 60, 62, 34, 39):
                return None
            out.append(c)
            i += 1
        else:
            return None
    back = bytes(out)
    again, _c, _s, _l = _hent_encode_raw(
        back, mode, line_size, eol)
    expect = again + (eol if _l else b"")
    if expect != body:
        return None
    return back


def hent_core(seq, line_size=64,
                alphabet_mode="primary",
                padding_mode="primary",
                line_mode="crlf",
                label_mode="primary",
                container_mode="primary",
                data_mode="wlit"):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    if label_mode == "lower":
        member_name = "identifiers"
    elif label_mode == "longer":
        member_name = "IDENTIFIERS DATA"
    else:
        member_name = "IDENTIFIERS"
    dict_bytes = 0
    if data_mode == "byte8":
        data_bits = 8 * n
        data_bytes = n
        payload = bytes(index[x] % 256 for x in seq)
        byte_pad = 0
    elif data_mode == "utf8":
        payload = "".join(
            str(x) + "\n" for x in seq).encode()
        data_bytes = len(payload)
        data_bits = 8 * data_bytes
        byte_pad = 0
    elif data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
        data_bits = n * wlit
        sym_bytes = (data_bits + 7) // 8
        data_bytes = dict_bytes + sym_bytes
        dictionary = b"".join(
            str(x).encode() + b"\n"
            for x in distinct)
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            sym = (packed << (
                sym_bytes * 8 - data_bits)
                ).to_bytes(sym_bytes, "big") \
                if sym_bytes else b""
        else:
            sym = bytes(sym_bytes)
        payload = dictionary + sym
        byte_pad = sym_bytes * 8 - data_bits
    else:
        data_bits = n * wlit
        data_bytes = (data_bits + 7) // 8
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            payload = (packed << (
                data_bytes * 8 - data_bits)
                ).to_bytes(data_bytes, "big") \
                if data_bytes else b""
        else:
            payload = bytes(data_bytes)
        byte_pad = data_bytes * 8 - data_bits
    eol = b"\r\n" if line_mode == "crlf" else b"\n"
    if container_mode == "crlfs_excluded":
        eol = b""
    if label_mode == "lower":
        header_text = (
            f"-----begin {member_name}-----")
        footer_text = (
            f"-----end {member_name}-----")
    else:
        header_text = (
            f"-----BEGIN {member_name}-----")
        footer_text = (
            f"-----END {member_name}-----")
    header_line = header_text.encode() + eol
    footer_line = footer_text.encode() + eol
    encoded, data_chars, stats, lines = \
        _hent_encode(payload, alphabet_mode,
                   line_size, eol)
    (lit_count, esc_count, litws_count,
     escws_count, pad_count, _enc_chars,
     max_line_len, mean_line_len,
     term_count, start_pos, term_pos,
     x_count, semi_count) = stats
    num_lines = len(lines)
    no_frame = container_mode in (
        "no_header_footer",
        "header_footer_excluded")
    frame_head = b"" if no_frame else header_line
    frame_tail = b"" if no_frame else footer_line
    body = encoded + (eol if lines else b"")
    text = frame_head + body + frame_tail
    split = {
        "header": 0 if no_frame else
            8 * len(header_text),
        "header_crlf": 0 if no_frame else
            8 * len(eol),
        "ampersand_chars": 8 * lit_count,
        "hash_chars": 8 * esc_count,
        "x_chars": 8 * x_count,
        "hex_digit_chars": 8 * term_count,
        "semicolon_chars": 8 * semi_count,
        "other_body_chars": 8 * term_pos,
        "line_crlfs":
            8 * len(eol) * pad_count,
        "final_crlf": 8 * len(eol)
            if lines else 0,
        "footer": 0 if no_frame else
            8 * len(footer_text),
        "footer_crlf": 0 if no_frame else
            8 * len(eol)}
    total = sum(split.values())
    assert total == 8 * len(text), (total, text)
    if container_mode == "data_only":
        total = data_bits
        split = {k: 0 for k in split}
    payload_bits = data_bits
    header_bits = total - payload_bits
    ok = True
    decoded = []
    if container_mode == "data_only":
        decoded = list(seq) if data_mode != "byte8" \
            or v <= 256 else []
        ok = decoded == seq
    else:
        raw = text
        if not no_frame:
            if not raw.startswith(header_line):
                ok = False
            raw = raw[len(header_line):]
            if not raw.endswith(footer_line):
                ok = False
            raw = raw[:len(raw) - len(footer_line)] \
                if footer_line else raw
        encoded_back = raw
        if encoded_back != body:
            ok = False
        payload_back = _hent_decode_body(
            encoded_back, alphabet_mode,
            line_size, eol,
            [len(r) for r in lines])
        if payload_back is None:
            ok = False
            payload_back = b""
        expect_len = data_bytes + (
            4 if alphabet_mode == "check" else 0)
        if len(payload_back) != expect_len:
            ok = False
        if alphabet_mode == "check":
            if len(payload_back) < 4:
                ok = False
                payload_back = b""
            else:
                body, chk = (payload_back[:-4],
                             payload_back[-4:])
                digest = hashlib.sha256(
                    hashlib.sha256(body).digest()
                    ).digest()
                if chk != digest[:4]:
                    ok = False
                payload_back = body
        if payload_back != payload:
            ok = False
        if len(payload_back) != data_bytes:
            ok = False
        fork = payload_back
        if data_mode == "byte8":
            decoded = [distinct[b] if b < v else None
                       for b in fork]
        elif data_mode == "utf8":
            decoded = fork.decode().splitlines() \
                if fork else []
        elif data_mode == "dictionary":
            sym = fork[dict_bytes:]
            if wlit and n:
                packed = int.from_bytes(sym, "big")
                total_sym_bits = len(sym) * 8
                decoded = []
                for t in range(n):
                    shift = total_sym_bits \
                        - wlit * (t + 1)
                    _sym = ((packed >> shift)
                        & ((1 << wlit) - 1))
                    decoded.append(
                        distinct[_sym]
                        if _sym < v else None)
            else:
                decoded = []
        else:
            if wlit and n:
                packed = int.from_bytes(fork, "big")
                decoded = []
                for t in range(n):
                    shift = data_bytes * 8 \
                        - wlit * (t + 1)
                    _sym = ((packed >> shift)
                        & ((1 << wlit) - 1))
                    decoded.append(
                        distinct[_sym]
                        if _sym < v else None)
            else:
                decoded = []
        ok = bool(ok and decoded == seq)
    elements = []
    element_bases = []
    cumulative = 0
    for t, x in enumerate(seq):
        charge = wlit if data_mode in (
            "wlit", "dictionary") else 8
        cumulative += charge
        elements.append(
            (t + 1, 0, "literal", t + 1, 1,
             (x, index[x]), charge, cumulative))
        element_bases.append(charge)
    allocated = [0.0] * n
    if n:
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + header_bits / n
            else:
                allocated[t] = (wlit if data_mode in
                                ("wlit", "dictionary")
                                else 8) \
                    + header_bits / n
    counts = Counter()
    counts["entry"] = 1
    counts["literal"] = n
    per_entry = ((0, n, "hent", data_mode, n,
                  8 * len(header_line),
                  8 * data_bytes, byte_pad,
                  data_bytes),)
    header_vals = (
        header_text, member_name, line_size,
        alphabet_mode, line_size, data_bytes,
        num_lines, len(header_line),
        data_chars, pad_count, byte_pad,
        len(text), data_chars, num_lines,
        litws_count, len(footer_line),
        len(footer_line), len(text), line_size,
        data_mode, len(header_line), byte_pad)
    header_hex = (
        tuple(member_name.encode()),
        tuple(b"-----BEGIN"),
        tuple(str(line_size).encode()),
        tuple(header_text.encode()),
        tuple(footer_text.encode()),
        tuple(b"-----END"))
    fields = (("header", len(header_line)),
              ("data_bytes", data_bytes),
              ("lines", num_lines),
              ("encoded_chars", data_chars),
              ("line_breaks",
               pad_count),
              ("entity_count",
               litws_count),
              ("text_bytes", len(text)),
              ("ampersand_count", lit_count),
              ("hash_count", esc_count),
              ("first_entity_pos",
               escws_count),
              ("max_line_len", max_line_len),
              ("mean_line_len",
               mean_line_len),
              ("hex_digit_count",
               term_count),
              ("hex_digit_distribution",
               start_pos),
              ("other_body_chars",
               term_pos),
              ("x_count", x_count),
              ("semicolon_count", semi_count),
              ("body_chars", data_chars))
    return {"total": total, "header": header_bits,
            "preamble": header_bits,
            "payload": payload_bits,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": Counter(seq),
            "split": split,
            "chunks": 1,
            "chunk_size": line_size,
            "window": line_size,
            "per_chunk": per_entry,
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits": 8 * data_bytes,
            "packed_bytes": data_bytes,
            "metadata": {"bytes": len(text),
                         "pack": 1,
                         "unpack": 2,
                         "files": 1,
                         "name_bytes":
                             len(member_name)},
            "lit_bits": data_bits,
            "rep_bits": byte_pad,
            "exp_bits": 8 * pad_count,
            "uncomp_bits": 8 * dict_bytes,
            "files": 1,
            "extra_n": 0,
            "archive_blocks": 2,
            "fixed": header_bits,
            "covering_counts": Counter(seq),
            "covered_counts": Counter(),
            "distinct": distinct,
            "check": len(text),
            "check_hex": tuple(
                member_name.encode()),
            "data_bytes": data_bytes,
            "data_padded_bytes":
                data_bytes + pad_count,
            "total_bytes": total // 8
            if container_mode != "data_only"
            else data_bytes,
            "trailer": 0,
            "subtotal_bytes":
                data_bytes + pad_count,
            "archive_pad_bytes": pad_count,
            "archive_block": 2,
            "dict_bytes": dict_bytes,
            "header_vals": header_vals,
            "header_hex": header_hex,
            "trailer_vals": (num_lines,
                             data_chars,
                             pad_count,
                             data_chars),
            "trailer_hex": (
                tuple(footer_line),
                tuple(member_name.encode())),
            "magic": ("-----BEGIN",),
            "namesize": len(member_name),
            "mode": line_size,
            "header_name_padded": len(header_line),
            "trailer_padded": 0,
            "member_name": member_name,
            "end_magic": (0, len(member_name), 0),
            "fields": fields,
            "decode_ok": ok,
            "covered": len(decoded) if ok else 0,
            "consumed": total if ok else 0,
            "trailing": 0,
            "header_block": len(header_line),
            "main_block": len(header_line),
            "file_block": len(header_line),
            "archive_block_bytes":
                len(header_line) + len(footer_line),
            "dir_offset": len(header_line),
            "dir_length": num_lines,
            "offsets": (len(header_line),),
            "header_bytes": header_line,
            "hent_text": text,
            "entity_chars": litws_count,
            "hent_data": payload,
            "hent_encoded": encoded}



def _css_escape(byte, mode):
    if mode == "lower":
        return "\\%06x" % (0x100 + byte)
    if mode == "minimal":
        return "\\%X " % (0x100 + byte)
    if mode == "hex4":
        return "\\%04X " % (0x100 + byte)
    if mode == "hex5":
        return "\\%05X " % (0x100 + byte)
    if mode == "hex6space":
        return "\\%06X " % (0x100 + byte)
    if mode == "hent":
        return "&#x%03X;" % (0x100 + byte)
    if mode == "uesc":
        return "\\u%04X" % (0x100 + byte)
    if mode == "xesc":
        return "\\x%02X" % byte
    if mode == "offset0200":
        return "\\%06X" % (0x200 + byte)
    if mode == "chrprint":
        if 0x20 <= byte <= 0x7E and byte != 92:
            return chr(byte)
        return "\\%06X" % (0x100 + byte)
    return "\\%06X" % (0x100 + byte)


def _css_body_raw(data, mode):
    return "".join(
        _css_escape(byte, mode)
        for byte in data).encode("ascii")


def _css_pattern(mode):
    if mode == "lower":
        return re.compile(rb"\\([0-9a-f]{6})")
    if mode == "minimal":
        return re.compile(rb"\\([0-9A-F]{3}) ")
    if mode == "hex4":
        return re.compile(rb"\\([0-9A-F]{4}) ")
    if mode == "hex5":
        return re.compile(rb"\\([0-9A-F]{5}) ")
    if mode == "hex6space":
        return re.compile(rb"\\([0-9A-F]{6}) ")
    if mode == "hent":
        return re.compile(rb"&#x([0-9A-F]{3});")
    if mode == "uesc":
        return re.compile(rb"\\u([0-9A-F]{4})")
    if mode == "xesc":
        return re.compile(rb"\\x([0-9A-F]{2})")
    return re.compile(rb"\\([0-9A-F]{6})")


def _css_scan(raw, mode):
    # backslash,leading,esc,first,hex,dist,
    # other,space,rest_hex
    dist = [0] * 16
    ent = 0
    first = -1
    hex_count = 0
    backslash = 0
    leading = 0
    space = 0
    pat = _css_pattern(mode)
    i = 0
    while i < len(raw):
        m = pat.match(raw, i)
        if m:
            if first < 0:
                first = i
            ent += 1
            token = m.group(0)
            backslash += token.count(92)
            space += token.count(32)
            digits = m.group(1)
            lead = len(digits) - len(
                digits.lstrip(b"0"))
            leading += lead
            for c in digits:
                hex_count += 1
                dist[int(chr(c), 16)] += 1
            i = m.end()
        else:
            i += 1
    other = len(raw) - backslash - hex_count \
        - space
    return (backslash, leading, ent, first,
            hex_count, tuple(dist), other,
            space, hex_count - leading)


def _css_encode_raw(data, mode, line_size, eol):
    raw = _css_body_raw(data, mode)
    (backslash, leading, ent, first,
     hex_count, dist, other,
     space, rest_hex) = _css_scan(raw, mode)
    if line_size:
        lines = [raw[i:i + line_size]
                 for i in range(0, len(raw),
                                line_size)]
    else:
        lines = [raw] if raw else []
    pad_count = len(lines) - 1 if lines else 0
    body = eol.join(lines)
    encoded_chars = len(raw)
    phys = [len(r) for r in lines]
    stats = (backslash, leading, ent, first,
             pad_count, encoded_chars,
             max(phys) if phys else 0,
             round(sum(phys) / len(phys), 12)
             if phys else 0.0,
             hex_count, dist, other,
             space, rest_hex)
    return body, encoded_chars, stats, lines


def _css_encode(payload, alphabet_mode,
                line_size, eol):
    data = payload
    if alphabet_mode == "check":
        digest = hashlib.sha256(
            hashlib.sha256(payload).digest()
            ).digest()
        data = payload + digest[:4]
    return _css_encode_raw(data, alphabet_mode,
                           line_size, eol)


def _css_decode_body(body, mode, line_size,
                     eol, line_lens):
    if not body:
        return b"" if not line_lens else None
    contents = []
    pos = 0
    for idx, ln in enumerate(line_lens):
        content = body[pos:pos + ln]
        if len(content) != ln:
            return None
        pos += ln
        contents.append(content)
        if eol:
            if body[pos:pos + len(eol)] != eol:
                return None
            pos += len(eol)
    if pos != len(body):
        return None
    for row in contents:
        if line_size and len(row) > line_size:
            return None
        if mode not in ("chrprint", "minimal",
                        "hex4", "hex5",
                        "hex6space") and \
                row[-1:] in (b" ", b"\t"):
            return None
    text = b"".join(contents)
    if any(c >= 128 for c in text):
        return None
    out = bytearray()
    i = 0
    pat = _css_pattern(mode)
    while i < len(text):
        m = pat.match(text, i)
        if m:
            if mode == "offset0200":
                value = int(m.group(1), 16) - 0x200
            elif mode == "xesc":
                value = int(m.group(1), 16)
            else:
                value = int(m.group(1), 16) - 0x100
            if value < 0 or value > 255:
                return None
            out.append(value)
            i = m.end()
        elif mode == "chrprint":
            c = text[i]
            if not (0x20 <= c <= 0x7E) or c == 92:
                return None
            out.append(c)
            i += 1
        else:
            return None
    back = bytes(out)
    again, _c, _s, _l = _css_encode_raw(
        back, mode, line_size, eol)
    expect = again + (eol if _l else b"")
    if expect != body:
        return None
    return back


def css_core(seq, line_size=64,
                alphabet_mode="primary",
                padding_mode="primary",
                line_mode="crlf",
                label_mode="primary",
                container_mode="primary",
                data_mode="wlit"):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    if label_mode == "lower":
        member_name = "identifiers"
    elif label_mode == "longer":
        member_name = "IDENTIFIERS DATA"
    else:
        member_name = "IDENTIFIERS"
    dict_bytes = 0
    if data_mode == "byte8":
        data_bits = 8 * n
        data_bytes = n
        payload = bytes(index[x] % 256 for x in seq)
        byte_pad = 0
    elif data_mode == "utf8":
        payload = "".join(
            str(x) + "\n" for x in seq).encode()
        data_bytes = len(payload)
        data_bits = 8 * data_bytes
        byte_pad = 0
    elif data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
        data_bits = n * wlit
        sym_bytes = (data_bits + 7) // 8
        data_bytes = dict_bytes + sym_bytes
        dictionary = b"".join(
            str(x).encode() + b"\n"
            for x in distinct)
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            sym = (packed << (
                sym_bytes * 8 - data_bits)
                ).to_bytes(sym_bytes, "big") \
                if sym_bytes else b""
        else:
            sym = bytes(sym_bytes)
        payload = dictionary + sym
        byte_pad = sym_bytes * 8 - data_bits
    else:
        data_bits = n * wlit
        data_bytes = (data_bits + 7) // 8
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            payload = (packed << (
                data_bytes * 8 - data_bits)
                ).to_bytes(data_bytes, "big") \
                if data_bytes else b""
        else:
            payload = bytes(data_bytes)
        byte_pad = data_bytes * 8 - data_bits
    eol = b"\r\n" if line_mode == "crlf" else b"\n"
    if container_mode == "crlfs_excluded":
        eol = b""
    if label_mode == "lower":
        header_text = (
            f"-----begin {member_name}-----")
        footer_text = (
            f"-----end {member_name}-----")
    else:
        header_text = (
            f"-----BEGIN {member_name}-----")
        footer_text = (
            f"-----END {member_name}-----")
    header_line = header_text.encode() + eol
    footer_line = footer_text.encode() + eol
    encoded, data_chars, stats, lines = \
        _css_encode(payload, alphabet_mode,
                   line_size, eol)
    (lit_count, esc_count, litws_count,
     escws_count, pad_count, _enc_chars,
     max_line_len, mean_line_len,
     term_count, start_pos, term_pos,
     x_count, semi_count) = stats
    num_lines = len(lines)
    no_frame = container_mode in (
        "no_header_footer",
        "header_footer_excluded")
    frame_head = b"" if no_frame else header_line
    frame_tail = b"" if no_frame else footer_line
    body = encoded + (eol if lines else b"")
    text = frame_head + body + frame_tail
    split = {
        "header": 0 if no_frame else
            8 * len(header_text),
        "header_crlf": 0 if no_frame else
            8 * len(eol),
        "backslash_chars": 8 * lit_count,
        "leading_zero_hex_digit_chars":
            8 * esc_count,
        "other_hex_digit_chars":
            8 * semi_count,
        "space_chars": 8 * x_count,
        "other_body_chars": 8 * term_pos,
        "line_crlfs":
            8 * len(eol) * pad_count,
        "final_crlf": 8 * len(eol)
            if lines else 0,
        "footer": 0 if no_frame else
            8 * len(footer_text),
        "footer_crlf": 0 if no_frame else
            8 * len(eol)}
    total = sum(split.values())
    assert total == 8 * len(text), (total, text)
    if container_mode == "data_only":
        total = data_bits
        split = {k: 0 for k in split}
    payload_bits = data_bits
    header_bits = total - payload_bits
    ok = True
    decoded = []
    if container_mode == "data_only":
        decoded = list(seq) if data_mode != "byte8" \
            or v <= 256 else []
        ok = decoded == seq
    else:
        raw = text
        if not no_frame:
            if not raw.startswith(header_line):
                ok = False
            raw = raw[len(header_line):]
            if not raw.endswith(footer_line):
                ok = False
            raw = raw[:len(raw) - len(footer_line)] \
                if footer_line else raw
        encoded_back = raw
        if encoded_back != body:
            ok = False
        payload_back = _css_decode_body(
            encoded_back, alphabet_mode,
            line_size, eol,
            [len(r) for r in lines])
        if payload_back is None:
            ok = False
            payload_back = b""
        expect_len = data_bytes + (
            4 if alphabet_mode == "check" else 0)
        if len(payload_back) != expect_len:
            ok = False
        if alphabet_mode == "check":
            if len(payload_back) < 4:
                ok = False
                payload_back = b""
            else:
                body, chk = (payload_back[:-4],
                             payload_back[-4:])
                digest = hashlib.sha256(
                    hashlib.sha256(body).digest()
                    ).digest()
                if chk != digest[:4]:
                    ok = False
                payload_back = body
        if payload_back != payload:
            ok = False
        if len(payload_back) != data_bytes:
            ok = False
        fork = payload_back
        if data_mode == "byte8":
            decoded = [distinct[b] if b < v else None
                       for b in fork]
        elif data_mode == "utf8":
            decoded = fork.decode().splitlines() \
                if fork else []
        elif data_mode == "dictionary":
            sym = fork[dict_bytes:]
            if wlit and n:
                packed = int.from_bytes(sym, "big")
                total_sym_bits = len(sym) * 8
                decoded = []
                for t in range(n):
                    shift = total_sym_bits \
                        - wlit * (t + 1)
                    _sym = ((packed >> shift)
                        & ((1 << wlit) - 1))
                    decoded.append(
                        distinct[_sym]
                        if _sym < v else None)
            else:
                decoded = []
        else:
            if wlit and n:
                packed = int.from_bytes(fork, "big")
                decoded = []
                for t in range(n):
                    shift = data_bytes * 8 \
                        - wlit * (t + 1)
                    _sym = ((packed >> shift)
                        & ((1 << wlit) - 1))
                    decoded.append(
                        distinct[_sym]
                        if _sym < v else None)
            else:
                decoded = []
        ok = bool(ok and decoded == seq)
    elements = []
    element_bases = []
    cumulative = 0
    for t, x in enumerate(seq):
        charge = wlit if data_mode in (
            "wlit", "dictionary") else 8
        cumulative += charge
        elements.append(
            (t + 1, 0, "literal", t + 1, 1,
             (x, index[x]), charge, cumulative))
        element_bases.append(charge)
    allocated = [0.0] * n
    if n:
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + header_bits / n
            else:
                allocated[t] = (wlit if data_mode in
                                ("wlit", "dictionary")
                                else 8) \
                    + header_bits / n
    counts = Counter()
    counts["entry"] = 1
    counts["literal"] = n
    per_entry = ((0, n, "css", data_mode, n,
                  8 * len(header_line),
                  8 * data_bytes, byte_pad,
                  data_bytes),)
    header_vals = (
        header_text, member_name, line_size,
        alphabet_mode, line_size, data_bytes,
        num_lines, len(header_line),
        data_chars, pad_count, byte_pad,
        len(text), data_chars, num_lines,
        litws_count, len(footer_line),
        len(footer_line), len(text), line_size,
        data_mode, len(header_line), byte_pad)
    header_hex = (
        tuple(member_name.encode()),
        tuple(b"-----BEGIN"),
        tuple(str(line_size).encode()),
        tuple(header_text.encode()),
        tuple(footer_text.encode()),
        tuple(b"-----END"))
    fields = (("header", len(header_line)),
              ("data_bytes", data_bytes),
              ("lines", num_lines),
              ("encoded_chars", data_chars),
              ("line_breaks",
               pad_count),
              ("escape_count",
               litws_count),
              ("text_bytes", len(text)),
              ("backslash_count", lit_count),
              ("leading_zero_hex_digit_count",
               esc_count),
              ("first_escape_pos",
               escws_count),
              ("max_line_len", max_line_len),
              ("mean_line_len",
               mean_line_len),
              ("hex_digit_count",
               term_count),
              ("hex_digit_distribution",
               start_pos),
              ("other_body_chars",
               term_pos),
              ("space_count", x_count),
              ("other_hex_digit_count", semi_count),
              ("body_chars", data_chars))
    return {"total": total, "header": header_bits,
            "preamble": header_bits,
            "payload": payload_bits,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": Counter(seq),
            "split": split,
            "chunks": 1,
            "chunk_size": line_size,
            "window": line_size,
            "per_chunk": per_entry,
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits": 8 * data_bytes,
            "packed_bytes": data_bytes,
            "metadata": {"bytes": len(text),
                         "pack": 1,
                         "unpack": 2,
                         "files": 1,
                         "name_bytes":
                             len(member_name)},
            "lit_bits": data_bits,
            "rep_bits": byte_pad,
            "exp_bits": 8 * pad_count,
            "uncomp_bits": 8 * dict_bytes,
            "files": 1,
            "extra_n": 0,
            "archive_blocks": 2,
            "fixed": header_bits,
            "covering_counts": Counter(seq),
            "covered_counts": Counter(),
            "distinct": distinct,
            "check": len(text),
            "check_hex": tuple(
                member_name.encode()),
            "data_bytes": data_bytes,
            "data_padded_bytes":
                data_bytes + pad_count,
            "total_bytes": total // 8
            if container_mode != "data_only"
            else data_bytes,
            "trailer": 0,
            "subtotal_bytes":
                data_bytes + pad_count,
            "archive_pad_bytes": pad_count,
            "archive_block": 2,
            "dict_bytes": dict_bytes,
            "header_vals": header_vals,
            "header_hex": header_hex,
            "trailer_vals": (num_lines,
                             data_chars,
                             pad_count,
                             data_chars),
            "trailer_hex": (
                tuple(footer_line),
                tuple(member_name.encode())),
            "magic": ("-----BEGIN",),
            "namesize": len(member_name),
            "mode": line_size,
            "header_name_padded": len(header_line),
            "trailer_padded": 0,
            "member_name": member_name,
            "end_magic": (0, len(member_name), 0),
            "fields": fields,
            "decode_ok": ok,
            "covered": len(decoded) if ok else 0,
            "consumed": total if ok else 0,
            "trailing": 0,
            "header_block": len(header_line),
            "main_block": len(header_line),
            "file_block": len(header_line),
            "archive_block_bytes":
                len(header_line) + len(footer_line),
            "dir_offset": len(header_line),
            "dir_length": num_lines,
            "offsets": (len(header_line),),
            "header_bytes": header_line,
            "css_text": text,
            "escape_chars": litws_count,
            "css_data": payload,
            "css_encoded": encoded}



def _js_escape(byte, mode):
    if mode == "lower":
        return "\\u{%03x}" % (0x100 + byte)
    if mode == "leadingzero":
        return "\\u{0%03X}" % (0x100 + byte)
    if mode == "uesc":
        return "\\u%04X" % (0x100 + byte)
    if mode == "cssesc":
        return "\\%06X" % (0x100 + byte)
    if mode == "hent":
        return "&#x%03X;" % (0x100 + byte)
    if mode == "xesc":
        return "\\x%02X" % byte
    if mode == "octal":
        return "\\%03o" % byte
    if mode == "offset0200":
        return "\\u{%03X}" % (0x200 + byte)
    if mode == "chrprint":
        if 0x20 <= byte <= 0x7E and byte != 92:
            return chr(byte)
        return "\\u{%03X}" % (0x100 + byte)
    return "\\u{%03X}" % (0x100 + byte)


def _js_body_raw(data, mode):
    return "".join(
        _js_escape(byte, mode)
        for byte in data).encode("ascii")


def _js_pattern(mode):
    if mode == "lower":
        return re.compile(rb"\\u\{([0-9a-f]{3})\}")
    if mode == "leadingzero":
        return re.compile(
            rb"\\u\{(0[0-9A-F]{3})\}")
    if mode == "uesc":
        return re.compile(rb"\\u([0-9A-F]{4})")
    if mode == "cssesc":
        return re.compile(rb"\\([0-9A-F]{6})")
    if mode == "hent":
        return re.compile(rb"&#x([0-9A-F]{3});")
    if mode == "xesc":
        return re.compile(rb"\\x([0-9A-F]{2})")
    if mode == "octal":
        return re.compile(rb"\\([0-7]{3})")
    return re.compile(rb"\\u\{([0-9A-F]{3})\}")


def _js_scan(raw, mode):
    # backslash,u,esc,first,hex,dist,other,
    # brace,first_digit_one
    dist = [0] * 16
    ent = 0
    first = -1
    hex_count = 0
    backslash = 0
    u_count = 0
    brace = 0
    first_one = 0
    pat = _js_pattern(mode)
    i = 0
    while i < len(raw):
        m = pat.match(raw, i)
        if m:
            if first < 0:
                first = i
            ent += 1
            token = m.group(0)
            backslash += token.count(92)
            u_count += token.count(117)
            brace += token.count(123) \
                + token.count(125)
            digits = m.group(1)
            if digits[:1] == b"1":
                first_one += 1
            for c in digits:
                hex_count += 1
                dist[int(chr(c), 16)] += 1
            i = m.end()
        else:
            i += 1
    other = len(raw) - backslash - u_count \
        - brace - hex_count
    return (backslash, u_count, ent, first,
            hex_count, tuple(dist), other,
            brace, first_one)


def _js_encode_raw(data, mode, line_size, eol):
    raw = _js_body_raw(data, mode)
    (backslash, u_count, ent, first,
     hex_count, dist, other,
     brace, first_one) = _js_scan(raw, mode)
    if line_size:
        lines = [raw[i:i + line_size]
                 for i in range(0, len(raw),
                                line_size)]
    else:
        lines = [raw] if raw else []
    pad_count = len(lines) - 1 if lines else 0
    body = eol.join(lines)
    encoded_chars = len(raw)
    phys = [len(r) for r in lines]
    stats = (backslash, u_count, ent, first,
             pad_count, encoded_chars,
             max(phys) if phys else 0,
             round(sum(phys) / len(phys), 12)
             if phys else 0.0,
             hex_count, dist, other,
             brace, first_one)
    return body, encoded_chars, stats, lines


def _js_encode(payload, alphabet_mode,
                line_size, eol):
    data = payload
    if alphabet_mode == "check":
        digest = hashlib.sha256(
            hashlib.sha256(payload).digest()
            ).digest()
        data = payload + digest[:4]
    return _js_encode_raw(data, alphabet_mode,
                           line_size, eol)


def _js_decode_body(body, mode, line_size,
                     eol, line_lens):
    if not body:
        return b"" if not line_lens else None
    contents = []
    pos = 0
    for idx, ln in enumerate(line_lens):
        content = body[pos:pos + ln]
        if len(content) != ln:
            return None
        pos += ln
        contents.append(content)
        if eol:
            if body[pos:pos + len(eol)] != eol:
                return None
            pos += len(eol)
    if pos != len(body):
        return None
    for row in contents:
        if line_size and len(row) > line_size:
            return None
        if mode != "chrprint" and \
                row[-1:] in (b" ", b"\t"):
            return None
    text = b"".join(contents)
    if any(c >= 128 for c in text):
        return None
    out = bytearray()
    i = 0
    pat = _js_pattern(mode)
    while i < len(text):
        m = pat.match(text, i)
        if m:
            if mode == "offset0200":
                value = int(m.group(1), 16) - 0x200
            elif mode == "xesc":
                value = int(m.group(1), 16)
            elif mode == "octal":
                value = int(m.group(1), 8)
            else:
                value = int(m.group(1), 16) - 0x100
            if value < 0 or value > 255:
                return None
            out.append(value)
            i = m.end()
        elif mode == "chrprint":
            c = text[i]
            if not (0x20 <= c <= 0x7E) or c == 92:
                return None
            out.append(c)
            i += 1
        else:
            return None
    back = bytes(out)
    again, _c, _s, _l = _js_encode_raw(
        back, mode, line_size, eol)
    expect = again + (eol if _l else b"")
    if expect != body:
        return None
    return back


def js_core(seq, line_size=64,
                alphabet_mode="primary",
                padding_mode="primary",
                line_mode="crlf",
                label_mode="primary",
                container_mode="primary",
                data_mode="wlit"):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    if label_mode == "lower":
        member_name = "identifiers"
    elif label_mode == "longer":
        member_name = "IDENTIFIERS DATA"
    else:
        member_name = "IDENTIFIERS"
    dict_bytes = 0
    if data_mode == "byte8":
        data_bits = 8 * n
        data_bytes = n
        payload = bytes(index[x] % 256 for x in seq)
        byte_pad = 0
    elif data_mode == "utf8":
        payload = "".join(
            str(x) + "\n" for x in seq).encode()
        data_bytes = len(payload)
        data_bits = 8 * data_bytes
        byte_pad = 0
    elif data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
        data_bits = n * wlit
        sym_bytes = (data_bits + 7) // 8
        data_bytes = dict_bytes + sym_bytes
        dictionary = b"".join(
            str(x).encode() + b"\n"
            for x in distinct)
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            sym = (packed << (
                sym_bytes * 8 - data_bits)
                ).to_bytes(sym_bytes, "big") \
                if sym_bytes else b""
        else:
            sym = bytes(sym_bytes)
        payload = dictionary + sym
        byte_pad = sym_bytes * 8 - data_bits
    else:
        data_bits = n * wlit
        data_bytes = (data_bits + 7) // 8
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            payload = (packed << (
                data_bytes * 8 - data_bits)
                ).to_bytes(data_bytes, "big") \
                if data_bytes else b""
        else:
            payload = bytes(data_bytes)
        byte_pad = data_bytes * 8 - data_bits
    eol = b"\r\n" if line_mode == "crlf" else b"\n"
    if container_mode == "crlfs_excluded":
        eol = b""
    if label_mode == "lower":
        header_text = (
            f"-----begin {member_name}-----")
        footer_text = (
            f"-----end {member_name}-----")
    else:
        header_text = (
            f"-----BEGIN {member_name}-----")
        footer_text = (
            f"-----END {member_name}-----")
    header_line = header_text.encode() + eol
    footer_line = footer_text.encode() + eol
    encoded, data_chars, stats, lines = \
        _js_encode(payload, alphabet_mode,
                   line_size, eol)
    (lit_count, esc_count, litws_count,
     escws_count, pad_count, _enc_chars,
     max_line_len, mean_line_len,
     term_count, start_pos, term_pos,
     x_count, semi_count) = stats
    num_lines = len(lines)
    no_frame = container_mode in (
        "no_header_footer",
        "header_footer_excluded")
    frame_head = b"" if no_frame else header_line
    frame_tail = b"" if no_frame else footer_line
    body = encoded + (eol if lines else b"")
    text = frame_head + body + frame_tail
    split = {
        "header": 0 if no_frame else
            8 * len(header_text),
        "header_crlf": 0 if no_frame else
            8 * len(eol),
        "backslash_chars": 8 * lit_count,
        "u_chars": 8 * esc_count,
        "brace_chars": 8 * x_count,
        "hex_digit_chars": 8 * term_count,
        "other_body_chars": 8 * term_pos,
        "line_crlfs":
            8 * len(eol) * pad_count,
        "final_crlf": 8 * len(eol)
            if lines else 0,
        "footer": 0 if no_frame else
            8 * len(footer_text),
        "footer_crlf": 0 if no_frame else
            8 * len(eol)}
    total = sum(split.values())
    assert total == 8 * len(text), (total, text)
    if container_mode == "data_only":
        total = data_bits
        split = {k: 0 for k in split}
    payload_bits = data_bits
    header_bits = total - payload_bits
    ok = True
    decoded = []
    if container_mode == "data_only":
        decoded = list(seq) if data_mode != "byte8" \
            or v <= 256 else []
        ok = decoded == seq
    else:
        raw = text
        if not no_frame:
            if not raw.startswith(header_line):
                ok = False
            raw = raw[len(header_line):]
            if not raw.endswith(footer_line):
                ok = False
            raw = raw[:len(raw) - len(footer_line)] \
                if footer_line else raw
        encoded_back = raw
        if encoded_back != body:
            ok = False
        payload_back = _js_decode_body(
            encoded_back, alphabet_mode,
            line_size, eol,
            [len(r) for r in lines])
        if payload_back is None:
            ok = False
            payload_back = b""
        expect_len = data_bytes + (
            4 if alphabet_mode == "check" else 0)
        if len(payload_back) != expect_len:
            ok = False
        if alphabet_mode == "check":
            if len(payload_back) < 4:
                ok = False
                payload_back = b""
            else:
                body, chk = (payload_back[:-4],
                             payload_back[-4:])
                digest = hashlib.sha256(
                    hashlib.sha256(body).digest()
                    ).digest()
                if chk != digest[:4]:
                    ok = False
                payload_back = body
        if payload_back != payload:
            ok = False
        if len(payload_back) != data_bytes:
            ok = False
        fork = payload_back
        if data_mode == "byte8":
            decoded = [distinct[b] if b < v else None
                       for b in fork]
        elif data_mode == "utf8":
            decoded = fork.decode().splitlines() \
                if fork else []
        elif data_mode == "dictionary":
            sym = fork[dict_bytes:]
            if wlit and n:
                packed = int.from_bytes(sym, "big")
                total_sym_bits = len(sym) * 8
                decoded = []
                for t in range(n):
                    shift = total_sym_bits \
                        - wlit * (t + 1)
                    _sym = ((packed >> shift)
                        & ((1 << wlit) - 1))
                    decoded.append(
                        distinct[_sym]
                        if _sym < v else None)
            else:
                decoded = []
        else:
            if wlit and n:
                packed = int.from_bytes(fork, "big")
                decoded = []
                for t in range(n):
                    shift = data_bytes * 8 \
                        - wlit * (t + 1)
                    _sym = ((packed >> shift)
                        & ((1 << wlit) - 1))
                    decoded.append(
                        distinct[_sym]
                        if _sym < v else None)
            else:
                decoded = []
        ok = bool(ok and decoded == seq)
    elements = []
    element_bases = []
    cumulative = 0
    for t, x in enumerate(seq):
        charge = wlit if data_mode in (
            "wlit", "dictionary") else 8
        cumulative += charge
        elements.append(
            (t + 1, 0, "literal", t + 1, 1,
             (x, index[x]), charge, cumulative))
        element_bases.append(charge)
    allocated = [0.0] * n
    if n:
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + header_bits / n
            else:
                allocated[t] = (wlit if data_mode in
                                ("wlit", "dictionary")
                                else 8) \
                    + header_bits / n
    counts = Counter()
    counts["entry"] = 1
    counts["literal"] = n
    per_entry = ((0, n, "js", data_mode, n,
                  8 * len(header_line),
                  8 * data_bytes, byte_pad,
                  data_bytes),)
    header_vals = (
        header_text, member_name, line_size,
        alphabet_mode, line_size, data_bytes,
        num_lines, len(header_line),
        data_chars, pad_count, byte_pad,
        len(text), data_chars, num_lines,
        litws_count, len(footer_line),
        len(footer_line), len(text), line_size,
        data_mode, len(header_line), byte_pad)
    header_hex = (
        tuple(member_name.encode()),
        tuple(b"-----BEGIN"),
        tuple(str(line_size).encode()),
        tuple(header_text.encode()),
        tuple(footer_text.encode()),
        tuple(b"-----END"))
    fields = (("header", len(header_line)),
              ("data_bytes", data_bytes),
              ("lines", num_lines),
              ("encoded_chars", data_chars),
              ("line_breaks",
               pad_count),
              ("escape_count",
               litws_count),
              ("text_bytes", len(text)),
              ("backslash_count", lit_count),
              ("u_count", esc_count),
              ("first_escape_pos",
               escws_count),
              ("max_line_len", max_line_len),
              ("mean_line_len",
               mean_line_len),
              ("hex_digit_count",
               term_count),
              ("hex_digit_distribution",
               start_pos),
              ("other_body_chars",
               term_pos),
              ("brace_count", x_count),
              ("first_hex_digit_one_count",
               semi_count),
              ("body_chars", data_chars))
    return {"total": total, "header": header_bits,
            "preamble": header_bits,
            "payload": payload_bits,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": Counter(seq),
            "split": split,
            "chunks": 1,
            "chunk_size": line_size,
            "window": line_size,
            "per_chunk": per_entry,
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits": 8 * data_bytes,
            "packed_bytes": data_bytes,
            "metadata": {"bytes": len(text),
                         "pack": 1,
                         "unpack": 2,
                         "files": 1,
                         "name_bytes":
                             len(member_name)},
            "lit_bits": data_bits,
            "rep_bits": byte_pad,
            "exp_bits": 8 * pad_count,
            "uncomp_bits": 8 * dict_bytes,
            "files": 1,
            "extra_n": 0,
            "archive_blocks": 2,
            "fixed": header_bits,
            "covering_counts": Counter(seq),
            "covered_counts": Counter(),
            "distinct": distinct,
            "check": len(text),
            "check_hex": tuple(
                member_name.encode()),
            "data_bytes": data_bytes,
            "data_padded_bytes":
                data_bytes + pad_count,
            "total_bytes": total // 8
            if container_mode != "data_only"
            else data_bytes,
            "trailer": 0,
            "subtotal_bytes":
                data_bytes + pad_count,
            "archive_pad_bytes": pad_count,
            "archive_block": 2,
            "dict_bytes": dict_bytes,
            "header_vals": header_vals,
            "header_hex": header_hex,
            "trailer_vals": (num_lines,
                             data_chars,
                             pad_count,
                             data_chars),
            "trailer_hex": (
                tuple(footer_line),
                tuple(member_name.encode())),
            "magic": ("-----BEGIN",),
            "namesize": len(member_name),
            "mode": line_size,
            "header_name_padded": len(header_line),
            "trailer_padded": 0,
            "member_name": member_name,
            "end_magic": (0, len(member_name), 0),
            "fields": fields,
            "decode_ok": ok,
            "covered": len(decoded) if ok else 0,
            "consumed": total if ok else 0,
            "trailing": 0,
            "header_block": len(header_line),
            "main_block": len(header_line),
            "file_block": len(header_line),
            "archive_block_bytes":
                len(header_line) + len(footer_line),
            "dir_offset": len(header_line),
            "dir_length": num_lines,
            "offsets": (len(header_line),),
            "header_bytes": header_line,
            "js_text": text,
            "escape_chars": litws_count,
            "js_data": payload,
            "js_encoded": encoded}



def _regex_escape(byte, mode):
    if mode == "lower":
        return "\\x{%03x}" % (0x100 + byte)
    if mode == "leadingzero":
        return "\\x{0%03X}" % (0x100 + byte)
    if mode == "jsesc":
        return "\\u{%03X}" % (0x100 + byte)
    if mode == "uesc":
        return "\\u%04X" % (0x100 + byte)
    if mode == "cssesc":
        return "\\%06X" % (0x100 + byte)
    if mode == "hent":
        return "&#x%03X;" % (0x100 + byte)
    if mode == "xesc":
        return "\\x%02X" % byte
    if mode == "octal":
        return "\\%03o" % byte
    if mode == "offset0200":
        return "\\x{%03X}" % (0x200 + byte)
    if mode == "chrprint":
        if 0x20 <= byte <= 0x7E and byte != 92:
            return chr(byte)
        return "\\x{%03X}" % (0x100 + byte)
    return "\\x{%03X}" % (0x100 + byte)


def _regex_body_raw(data, mode):
    return "".join(
        _regex_escape(byte, mode)
        for byte in data).encode("ascii")


def _regex_pattern(mode):
    if mode == "lower":
        return re.compile(rb"\\x\{([0-9a-f]{3})\}")
    if mode == "leadingzero":
        return re.compile(
            rb"\\x\{(0[0-9A-F]{3})\}")
    if mode == "jsesc":
        return re.compile(rb"\\u\{([0-9A-F]{3})\}")
    if mode == "uesc":
        return re.compile(rb"\\u([0-9A-F]{4})")
    if mode == "cssesc":
        return re.compile(rb"\\([0-9A-F]{6})")
    if mode == "hent":
        return re.compile(rb"&#x([0-9A-F]{3});")
    if mode == "xesc":
        return re.compile(rb"\\x([0-9A-F]{2})")
    if mode == "octal":
        return re.compile(rb"\\([0-7]{3})")
    return re.compile(rb"\\x\{([0-9A-F]{3})\}")


def _regex_scan(raw, mode):
    dist = [0] * 16
    ent = 0
    first = -1
    hex_count = 0
    backslash = 0
    x_count = 0
    brace = 0
    first_one = 0
    pat = _regex_pattern(mode)
    i = 0
    while i < len(raw):
        m = pat.match(raw, i)
        if m:
            if first < 0:
                first = i
            ent += 1
            token = m.group(0)
            backslash += token.count(92)
            x_count += token.count(120)
            brace += token.count(123) \
                + token.count(125)
            digits = m.group(1)
            if digits[:1] == b"1":
                first_one += 1
            for c in digits:
                hex_count += 1
                dist[int(chr(c), 16)] += 1
            i = m.end()
        else:
            i += 1
    other = len(raw) - backslash - x_count \
        - brace - hex_count
    return (backslash, x_count, ent, first,
            hex_count, tuple(dist), other,
            brace, first_one)


def _regex_encode_raw(data, mode, line_size, eol):
    raw = _regex_body_raw(data, mode)
    (backslash, x_count, ent, first,
     hex_count, dist, other,
     brace, first_one) = _regex_scan(raw, mode)
    if line_size:
        lines = [raw[i:i + line_size]
                 for i in range(0, len(raw),
                                line_size)]
    else:
        lines = [raw] if raw else []
    pad_count = len(lines) - 1 if lines else 0
    body = eol.join(lines)
    encoded_chars = len(raw)
    phys = [len(r) for r in lines]
    stats = (backslash, x_count, ent, first,
             pad_count, encoded_chars,
             max(phys) if phys else 0,
             round(sum(phys) / len(phys), 12)
             if phys else 0.0,
             hex_count, dist, other,
             brace, first_one)
    return body, encoded_chars, stats, lines


def _regex_encode(payload, alphabet_mode,
                line_size, eol):
    data = payload
    if alphabet_mode == "check":
        digest = hashlib.sha256(
            hashlib.sha256(payload).digest()
            ).digest()
        data = payload + digest[:4]
    return _regex_encode_raw(data, alphabet_mode,
                           line_size, eol)


def _regex_decode_body(body, mode, line_size,
                     eol, line_lens):
    if not body:
        return b"" if not line_lens else None
    contents = []
    pos = 0
    for idx, ln in enumerate(line_lens):
        content = body[pos:pos + ln]
        if len(content) != ln:
            return None
        pos += ln
        contents.append(content)
        if eol:
            if body[pos:pos + len(eol)] != eol:
                return None
            pos += len(eol)
    if pos != len(body):
        return None
    for row in contents:
        if line_size and len(row) > line_size:
            return None
        if mode != "chrprint" and \
                row[-1:] in (b" ", b"\t"):
            return None
    text = b"".join(contents)
    if any(c >= 128 for c in text):
        return None
    out = bytearray()
    i = 0
    pat = _regex_pattern(mode)
    while i < len(text):
        m = pat.match(text, i)
        if m:
            if mode == "offset0200":
                value = int(m.group(1), 16) - 0x200
            elif mode == "xesc":
                value = int(m.group(1), 16)
            elif mode == "octal":
                value = int(m.group(1), 8)
            else:
                value = int(m.group(1), 16) - 0x100
            if value < 0 or value > 255:
                return None
            out.append(value)
            i = m.end()
        elif mode == "chrprint":
            c = text[i]
            if not (0x20 <= c <= 0x7E) or c == 92:
                return None
            out.append(c)
            i += 1
        else:
            return None
    back = bytes(out)
    again, _c, _s, _l = _regex_encode_raw(
        back, mode, line_size, eol)
    expect = again + (eol if _l else b"")
    if expect != body:
        return None
    return back


def regex_core(seq, line_size=64,
                alphabet_mode="primary",
                padding_mode="primary",
                line_mode="crlf",
                label_mode="primary",
                container_mode="primary",
                data_mode="wlit"):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    if label_mode == "lower":
        member_name = "identifiers"
    elif label_mode == "longer":
        member_name = "IDENTIFIERS DATA"
    else:
        member_name = "IDENTIFIERS"
    dict_bytes = 0
    if data_mode == "byte8":
        data_bits = 8 * n
        data_bytes = n
        payload = bytes(index[x] % 256 for x in seq)
        byte_pad = 0
    elif data_mode == "utf8":
        payload = "".join(
            str(x) + "\n" for x in seq).encode()
        data_bytes = len(payload)
        data_bits = 8 * data_bytes
        byte_pad = 0
    elif data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
        data_bits = n * wlit
        sym_bytes = (data_bits + 7) // 8
        data_bytes = dict_bytes + sym_bytes
        dictionary = b"".join(
            str(x).encode() + b"\n"
            for x in distinct)
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            sym = (packed << (
                sym_bytes * 8 - data_bits)
                ).to_bytes(sym_bytes, "big") \
                if sym_bytes else b""
        else:
            sym = bytes(sym_bytes)
        payload = dictionary + sym
        byte_pad = sym_bytes * 8 - data_bits
    else:
        data_bits = n * wlit
        data_bytes = (data_bits + 7) // 8
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            payload = (packed << (
                data_bytes * 8 - data_bits)
                ).to_bytes(data_bytes, "big") \
                if data_bytes else b""
        else:
            payload = bytes(data_bytes)
        byte_pad = data_bytes * 8 - data_bits
    eol = b"\r\n" if line_mode == "crlf" else b"\n"
    if container_mode == "crlfs_excluded":
        eol = b""
    if label_mode == "lower":
        header_text = (
            f"-----begin {member_name}-----")
        footer_text = (
            f"-----end {member_name}-----")
    else:
        header_text = (
            f"-----BEGIN {member_name}-----")
        footer_text = (
            f"-----END {member_name}-----")
    header_line = header_text.encode() + eol
    footer_line = footer_text.encode() + eol
    encoded, data_chars, stats, lines = \
        _regex_encode(payload, alphabet_mode,
                   line_size, eol)
    (lit_count, esc_count, litws_count,
     escws_count, pad_count, _enc_chars,
     max_line_len, mean_line_len,
     term_count, start_pos, term_pos,
     x_count, semi_count) = stats
    num_lines = len(lines)
    no_frame = container_mode in (
        "no_header_footer",
        "header_footer_excluded")
    frame_head = b"" if no_frame else header_line
    frame_tail = b"" if no_frame else footer_line
    body = encoded + (eol if lines else b"")
    text = frame_head + body + frame_tail
    split = {
        "header": 0 if no_frame else
            8 * len(header_text),
        "header_crlf": 0 if no_frame else
            8 * len(eol),
        "backslash_chars": 8 * lit_count,
        "x_chars": 8 * esc_count,
        "brace_chars": 8 * x_count,
        "hex_digit_chars": 8 * term_count,
        "other_body_chars": 8 * term_pos,
        "line_crlfs":
            8 * len(eol) * pad_count,
        "final_crlf": 8 * len(eol)
            if lines else 0,
        "footer": 0 if no_frame else
            8 * len(footer_text),
        "footer_crlf": 0 if no_frame else
            8 * len(eol)}
    total = sum(split.values())
    assert total == 8 * len(text), (total, text)
    if container_mode == "data_only":
        total = data_bits
        split = {k: 0 for k in split}
    payload_bits = data_bits
    header_bits = total - payload_bits
    ok = True
    decoded = []
    if container_mode == "data_only":
        decoded = list(seq) if data_mode != "byte8" \
            or v <= 256 else []
        ok = decoded == seq
    else:
        raw = text
        if not no_frame:
            if not raw.startswith(header_line):
                ok = False
            raw = raw[len(header_line):]
            if not raw.endswith(footer_line):
                ok = False
            raw = raw[:len(raw) - len(footer_line)] \
                if footer_line else raw
        encoded_back = raw
        if encoded_back != body:
            ok = False
        payload_back = _regex_decode_body(
            encoded_back, alphabet_mode,
            line_size, eol,
            [len(r) for r in lines])
        if payload_back is None:
            ok = False
            payload_back = b""
        expect_len = data_bytes + (
            4 if alphabet_mode == "check" else 0)
        if len(payload_back) != expect_len:
            ok = False
        if alphabet_mode == "check":
            if len(payload_back) < 4:
                ok = False
                payload_back = b""
            else:
                body, chk = (payload_back[:-4],
                             payload_back[-4:])
                digest = hashlib.sha256(
                    hashlib.sha256(body).digest()
                    ).digest()
                if chk != digest[:4]:
                    ok = False
                payload_back = body
        if payload_back != payload:
            ok = False
        if len(payload_back) != data_bytes:
            ok = False
        fork = payload_back
        if data_mode == "byte8":
            decoded = [distinct[b] if b < v else None
                       for b in fork]
        elif data_mode == "utf8":
            decoded = fork.decode().splitlines() \
                if fork else []
        elif data_mode == "dictionary":
            sym = fork[dict_bytes:]
            if wlit and n:
                packed = int.from_bytes(sym, "big")
                total_sym_bits = len(sym) * 8
                decoded = []
                for t in range(n):
                    shift = total_sym_bits \
                        - wlit * (t + 1)
                    _sym = ((packed >> shift)
                        & ((1 << wlit) - 1))
                    decoded.append(
                        distinct[_sym]
                        if _sym < v else None)
            else:
                decoded = []
        else:
            if wlit and n:
                packed = int.from_bytes(fork, "big")
                decoded = []
                for t in range(n):
                    shift = data_bytes * 8 \
                        - wlit * (t + 1)
                    _sym = ((packed >> shift)
                        & ((1 << wlit) - 1))
                    decoded.append(
                        distinct[_sym]
                        if _sym < v else None)
            else:
                decoded = []
        ok = bool(ok and decoded == seq)
    elements = []
    element_bases = []
    cumulative = 0
    for t, x in enumerate(seq):
        charge = wlit if data_mode in (
            "wlit", "dictionary") else 8
        cumulative += charge
        elements.append(
            (t + 1, 0, "literal", t + 1, 1,
             (x, index[x]), charge, cumulative))
        element_bases.append(charge)
    allocated = [0.0] * n
    if n:
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + header_bits / n
            else:
                allocated[t] = (wlit if data_mode in
                                ("wlit", "dictionary")
                                else 8) \
                    + header_bits / n
    counts = Counter()
    counts["entry"] = 1
    counts["literal"] = n
    per_entry = ((0, n, "regex", data_mode, n,
                  8 * len(header_line),
                  8 * data_bytes, byte_pad,
                  data_bytes),)
    header_vals = (
        header_text, member_name, line_size,
        alphabet_mode, line_size, data_bytes,
        num_lines, len(header_line),
        data_chars, pad_count, byte_pad,
        len(text), data_chars, num_lines,
        litws_count, len(footer_line),
        len(footer_line), len(text), line_size,
        data_mode, len(header_line), byte_pad)
    header_hex = (
        tuple(member_name.encode()),
        tuple(b"-----BEGIN"),
        tuple(str(line_size).encode()),
        tuple(header_text.encode()),
        tuple(footer_text.encode()),
        tuple(b"-----END"))
    fields = (("header", len(header_line)),
              ("data_bytes", data_bytes),
              ("lines", num_lines),
              ("encoded_chars", data_chars),
              ("line_breaks",
               pad_count),
              ("escape_count",
               litws_count),
              ("text_bytes", len(text)),
              ("backslash_count", lit_count),
              ("x_count", esc_count),
              ("first_escape_pos",
               escws_count),
              ("max_line_len", max_line_len),
              ("mean_line_len",
               mean_line_len),
              ("hex_digit_count",
               term_count),
              ("hex_digit_distribution",
               start_pos),
              ("other_body_chars",
               term_pos),
              ("brace_count", x_count),
              ("first_hex_digit_one_count",
               semi_count),
              ("body_chars", data_chars))
    return {"total": total, "header": header_bits,
            "preamble": header_bits,
            "payload": payload_bits,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": Counter(seq),
            "split": split,
            "chunks": 1,
            "chunk_size": line_size,
            "window": line_size,
            "per_chunk": per_entry,
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits": 8 * data_bytes,
            "packed_bytes": data_bytes,
            "metadata": {"bytes": len(text),
                         "pack": 1,
                         "unpack": 2,
                         "files": 1,
                         "name_bytes":
                             len(member_name)},
            "lit_bits": data_bits,
            "rep_bits": byte_pad,
            "exp_bits": 8 * pad_count,
            "uncomp_bits": 8 * dict_bytes,
            "files": 1,
            "extra_n": 0,
            "archive_blocks": 2,
            "fixed": header_bits,
            "covering_counts": Counter(seq),
            "covered_counts": Counter(),
            "distinct": distinct,
            "check": len(text),
            "check_hex": tuple(
                member_name.encode()),
            "data_bytes": data_bytes,
            "data_padded_bytes":
                data_bytes + pad_count,
            "total_bytes": total // 8
            if container_mode != "data_only"
            else data_bytes,
            "trailer": 0,
            "subtotal_bytes":
                data_bytes + pad_count,
            "archive_pad_bytes": pad_count,
            "archive_block": 2,
            "dict_bytes": dict_bytes,
            "header_vals": header_vals,
            "header_hex": header_hex,
            "trailer_vals": (num_lines,
                             data_chars,
                             pad_count,
                             data_chars),
            "trailer_hex": (
                tuple(footer_line),
                tuple(member_name.encode())),
            "magic": ("-----BEGIN",),
            "namesize": len(member_name),
            "mode": line_size,
            "header_name_padded": len(header_line),
            "trailer_padded": 0,
            "member_name": member_name,
            "end_magic": (0, len(member_name), 0),
            "fields": fields,
            "decode_ok": ok,
            "covered": len(decoded) if ok else 0,
            "consumed": total if ok else 0,
            "trailing": 0,
            "header_block": len(header_line),
            "main_block": len(header_line),
            "file_block": len(header_line),
            "archive_block_bytes":
                len(header_line) + len(footer_line),
            "dir_offset": len(header_line),
            "dir_length": num_lines,
            "offsets": (len(header_line),),
            "header_bytes": header_line,
            "regex_text": text,
            "escape_chars": litws_count,
            "regex_data": payload,
            "regex_encoded": encoded}

_PROFILE_CACHE = {}



def _7z_u64(n):
    if n < 0x80:
        return 1
    if n < 0x4000:
        return 2
    if n < 0x200000:
        return 3
    if n < 0x10000000:
        return 4
    return min(9, 5 + (max(0, n.bit_length() - 28)
                       + 7) // 8)


def _7z_metadata(packed_bytes, n, coder="lzma2",
                 name_mode="identifiers",
                 bcj=False, extra_props=False,
                 files=1, folders=None,
                 folder_packed=None,
                 folder_sizes=None):
    if folders is None:
        folders = 1
        folder_packed = [packed_bytes]
        folder_sizes = [n]
    pack = (1 + _7z_u64(0) + _7z_u64(folders) + 1
            + sum(_7z_u64(x) for x in folder_packed)
            + 1 + 1 + 4 * folders + 1)
    if coder == "lzma1":
        coder_fields = 1 + 3 + _7z_u64(5) + 5
    elif coder == "copy":
        coder_fields = 1 + 1
    else:
        coder_fields = 1 + 1 + _7z_u64(1) + 1
    if bcj:
        coder_fields += 1 + 4
    unpack = (1 + 1 + _7z_u64(folders) + 1
              + folders * (_7z_u64(2 if bcj else 1)
                           + coder_fields)
              + 1 + sum(_7z_u64(x)
                        for x in folder_sizes)
              + (_7z_u64(n) if bcj else 0)
              + 1 + 1 + 4 * folders + 1)
    if name_mode == "none":
        name_prop = 0
        name_bytes = 0
    elif name_mode == "x":
        name_bytes = 4
        name_prop = 1 + _7z_u64(1 + 4 * files) + 1 \
            + 4 * files
    else:
        name_bytes = 24
        name_prop = 1 + _7z_u64(1 + 24 * files) + 1 \
            + 24 * files
    files_info = (1 + _7z_u64(files) + name_prop
                  + (32 if extra_props else 0) + 1)
    total = 1 + 1 + pack + unpack + 1 + files_info + 1
    return {"bytes": total, "pack": pack,
            "unpack": unpack, "files": files_info,
            "name_bytes": name_bytes,
            "name_prop": name_prop}


def sevenz_core(seq, chunk_size=4096, window=4096,
                min_match=2, max_len=273,
                overlap=True, lazy=False,
                tie_largest=False, rep_ring=4,
                coder="lzma2",
                container_mode="primary",
                name_mode="identifiers",
                solid=None, bcj=False,
                extra_props=False):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    wlit = max(1, ceil_log2(v)) if v else 0
    eff_chunk = chunk_size if coder == "lzma2" \
        else max(1, n)
    chunks_seq = [seq[i:i + eff_chunk]
                  for i in range(0, n, eff_chunk)] \
        if n else []
    elements = []
    element_bases = []
    allocated = [0.0] * n
    covering_counts = Counter()
    covered_counts = Counter()
    lit_freq = Counter()
    counts = Counter()
    ml_vals = []
    of_vals = []
    rep_slots = []
    per_chunk = []
    chunk_headers = 0
    token_bits_total = 0
    lit_bits = rep_bits = exp_bits = 0
    uncomp_bits = 0
    end_marker_bits = 0
    padding_bits = 0
    packed_bits = 0
    cumulative = 0
    decoded = []
    ok = True
    folder_packed = []
    for ci, chunk in enumerate(chunks_seq):
        base = ci * eff_chunk
        m = len(chunk)
        if coder == "copy":
            payload = m * wlit
            pad = (-payload) % 8
            header_bits = 0
            counts["uncompressed_chunk"] += 1
            cumulative += payload
            elements.append(
                (len(elements) + 1, ci,
                 "uncompressed", base + 1, m, 0,
                 payload, cumulative))
            element_bases.append(payload)
            for t in range(m):
                allocated[base + t] += wlit
            for x in set(chunk):
                covering_counts[x] += 1
            uncomp_bits += payload
            padding_bits += pad
            packed_bits += payload + pad
            folder_packed.append((payload + pad) // 8)
            per_chunk.append(
                (ci, m, "copy", "copy", 0,
                 header_bits, payload, pad, 0))
            decoded.extend(chunk)
            continue
        raw = []
        i = 0
        while i < m:
            ell, d = _lzss_best(chunk, i, window,
                                max_len, overlap,
                                tie_largest)
            emit_literal = ell < min_match
            if lazy and not emit_literal \
                    and i + 1 < m:
                ell_next, _dn = _lzss_best(
                    chunk, i + 1, window, max_len,
                    overlap, tie_largest)
                if ell_next >= ell + 1:
                    emit_literal = True
            if emit_literal:
                raw.append((i, "literal",
                            chunk[i], 1))
                i += 1
            else:
                raw.append((i, "match", d, ell))
                i += ell
        ring = [1, 1, 1, 1] if rep_ring > 0 else []
        tokens = []
        token_bits = 0
        for start, kind, arg, ell in raw:
            if kind == "literal":
                charge = 2 + wlit
                tokens.append(
                    (kind, start, ell, arg, -1,
                     charge))
            else:
                len_code = ceil_log2(ell)
                if rep_ring > 0 and arg in ring:
                    slot = ring.index(arg)
                    charge = 4 + len_code
                    tkind = "rep_match"
                else:
                    slot = -1
                    charge = 20 + len_code
                    tkind = "explicit_match"
                if rep_ring > 0:
                    if arg in ring:
                        ring.remove(arg)
                    ring.insert(0, arg)
                    del ring[rep_ring:]
                tokens.append(
                    (tkind, start, ell, arg, slot,
                     charge))
            token_bits += charge
        if coder == "lzma1":
            choice = "lzma"
            header_bits = 0
            payload = token_bits + 32
            pad = (-payload) % 8
            savings = 0
            reset = "lzma1"
        else:
            lzma_payload = token_bits + 32
            lzma_pad = (-lzma_payload) % 8
            uncomp_payload = m * wlit
            uncomp_pad = (-uncomp_payload) % 8
            if 48 + lzma_payload + lzma_pad \
                    <= 24 + uncomp_payload \
                    + uncomp_pad:
                choice = "lzma"
            else:
                choice = "uncompressed"
            savings = (24 + uncomp_payload
                       + uncomp_pad
                       - (48 + lzma_payload
                          + lzma_pad))
            if choice == "lzma":
                header_bits = 48
                payload = lzma_payload
                pad = lzma_pad
                reset = "dict+state+props"
            else:
                header_bits = 24
                payload = uncomp_payload
                pad = uncomp_pad
                reset = "uncompressed"
                savings = -savings
        chunk_headers += header_bits
        padding_bits += pad
        packed_bits += header_bits + payload + pad
        folder_packed.append(
            (header_bits + payload + pad + 8) // 8
            if solid == "nonsolid" else 0)
        counts[choice + "_chunk"] += 1
        per_chunk.append(
            (ci, m, choice, reset,
             len(tokens) if choice == "lzma" else 0,
             header_bits, payload, pad, savings))
        if choice == "lzma":
            token_bits_total += token_bits
            end_marker_bits += 32
            for tkind, start, ell, arg, slot, \
                    charge in tokens:
                counts[tkind] += 1
                if tkind == "literal":
                    lit_bits += charge
                elif tkind == "rep_match":
                    rep_bits += charge
                else:
                    exp_bits += charge
                cumulative += charge
                elements.append(
                    (len(elements) + 1, ci, tkind,
                     base + start + 1, ell, arg,
                     charge, cumulative))
                element_bases.append(charge)
                per = charge / ell
                for t in range(ell):
                    allocated[base + start + t] \
                        += per
                for x in set(chunk[start:
                                   start + ell]):
                    covering_counts[x] += 1
                if tkind == "literal":
                    lit_freq[arg] += 1
                else:
                    ml_vals.append(ell)
                    of_vals.append(arg)
                    if slot >= 0:
                        rep_slots.append(slot)
                    for t in range(ell):
                        covered_counts[
                            chunk[start + t]] += 1
            out = []
            for tkind, start, ell, arg, slot, \
                    charge in tokens:
                if tkind == "literal":
                    out.append(arg)
                elif not arg or arg > len(out):
                    ok = False
                    break
                else:
                    for _ in range(ell):
                        out.append(out[-arg])
        else:
            uncomp_bits += payload
            cumulative += payload
            elements.append(
                (len(elements) + 1, ci,
                 "uncompressed", base + 1, m, 0,
                 payload, cumulative))
            element_bases.append(payload)
            for t in range(m):
                allocated[base + t] += wlit
            for x in set(chunk):
                covering_counts[x] += 1
            out = list(chunk)
        if out != chunk:
            ok = False
        decoded.extend(out)
    end_control = 8 if coder == "lzma2" and n else 0
    if solid == "nonsolid" and len(chunks_seq) > 1:
        end_control = 8 * len(chunks_seq)
    packed_bits += end_control
    packed_bytes = packed_bits // 8
    files = 1
    if solid in ("solid", "nonsolid"):
        files = max(1, -(-n // 4096)) if n else 1
    if solid == "nonsolid":
        meta = _7z_metadata(
            packed_bytes, n, coder=coder,
            name_mode=name_mode, bcj=bcj,
            extra_props=extra_props, files=files,
            folders=len(chunks_seq) or 1,
            folder_packed=folder_packed or [0],
            folder_sizes=[len(c)
                          for c in chunks_seq]
            or [0])
    else:
        meta = _7z_metadata(
            packed_bytes, n, coder=coder,
            name_mode=name_mode, bcj=bcj,
            extra_props=extra_props, files=files)
    signature = 256
    metadata_bits = 8 * meta["bytes"]
    if container_mode == "encoded_header":
        h_bytes = meta["bytes"]
        header_packed = 24 + 8 * h_bytes + 8
        enc = _7z_metadata(header_packed // 8,
                           h_bytes)
        # kEncodedHeader + StreamsInfo (pack+
        # unpack+end), no FilesInfo/Header ids.
        enc_bytes = 1 + enc["pack"] + enc["unpack"] \
            + 1
        metadata_bits = 8 * enc_bytes \
            + header_packed
        meta = dict(meta, bytes=enc_bytes,
                    encoded_header_packed=
                    header_packed)
    elif container_mode == "no_signature":
        signature = 0
    elif container_mode == "no_metadata":
        metadata_bits = 0
    elif container_mode == "no_container":
        signature = 0
        metadata_bits = 0
    token_payload = token_bits_total + uncomp_bits
    split = {"signature": signature,
             "metadata": metadata_bits,
             "chunk_headers": chunk_headers,
             "tokens": token_payload,
             "end_marker": end_marker_bits,
             "padding": padding_bits,
             "end_control": end_control}
    total = sum(split.values())
    payload = token_payload + end_marker_bits
    header = total - payload
    fixed = total - token_payload
    if n:
        per = fixed / n
        for t in range(n):
            allocated[t] += per
    ok = bool(ok and decoded == seq)
    return {"total": total, "header": header,
            "preamble": header, "payload": payload,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": lit_freq,
            "split": split,
            "chunks": len(chunks_seq),
            "chunk_size": chunk_size,
            "window": window,
            "per_chunk": tuple(per_chunk),
            "counts": counts,
            "ml_vals": ml_vals, "of_vals": of_vals,
            "rep_slots": rep_slots,
            "wlit": wlit,
            "packed_bits": packed_bits,
            "packed_bytes": packed_bytes,
            "metadata": meta,
            "lit_bits": lit_bits,
            "rep_bits": rep_bits,
            "exp_bits": exp_bits,
            "uncomp_bits": uncomp_bits,
            "files": files,
            "fixed": fixed,
            "covering_counts": covering_counts,
            "covered_counts": covered_counts,
            "distinct": distinct,
            "decode_ok": ok, "covered": len(decoded),
            "consumed": total if ok else 0,
            "trailing": 0}

_PROFILE_CACHE = {}




def _shell_escape(byte, mode):
    if mode == "lower":
        return "$'\\u01%02x'" % byte
    if mode == "bare":
        return "\\u01%02X" % byte
    if mode == "octal":
        return "$'\\%03o'" % byte
    if mode == "hexshell":
        return "$'\\x%02X'" % byte
    if mode == "regexesc":
        return "\\x{%03X}" % (0x100 + byte)
    if mode == "jsesc":
        return "\\u{%03X}" % (0x100 + byte)
    if mode == "cssesc":
        return "\\%06X" % (0x100 + byte)
    if mode == "hent":
        return "&#x%03X;" % (0x100 + byte)
    if mode == "offset0200":
        return "$'\\u02%02X'" % byte
    if mode == "chrprint":
        if 0x20 <= byte <= 0x7E and \
                byte not in (36, 39, 92):
            return chr(byte)
        return "$'\\u01%02X'" % byte
    return "$'\\u01%02X'" % byte


def _shell_body_raw(data, mode):
    return "".join(
        _shell_escape(byte, mode)
        for byte in data).encode("ascii")


def _shell_pattern(mode):
    if mode == "lower":
        return re.compile(
            rb"\$'\\u01([0-9a-f]{2})'")
    if mode == "bare":
        return re.compile(rb"\\u01([0-9A-F]{2})")
    if mode == "octal":
        return re.compile(rb"\$'\\([0-7]{3})'")
    if mode == "hexshell":
        return re.compile(
            rb"\$'\\x([0-9A-F]{2})'")
    if mode == "regexesc":
        return re.compile(
            rb"\\x\{([0-9A-F]{3})\}")
    if mode == "jsesc":
        return re.compile(
            rb"\\u\{([0-9A-F]{3})\}")
    if mode == "cssesc":
        return re.compile(rb"\\([0-9A-F]{6})")
    if mode == "hent":
        return re.compile(rb"&#x([0-9A-F]{3});")
    if mode == "offset0200":
        return re.compile(
            rb"\$'\\u02([0-9A-F]{2})'")
    return re.compile(rb"\$'\\u01([0-9A-F]{2})'")


def _shell_scan(raw, mode):
    dist = [0] * 16
    ent = 0
    first = -1
    hex_count = 0
    dollar = 0
    quote = 0
    backslash = 0
    u_count = 0
    zero = 0
    one = 0
    pat = _shell_pattern(mode)
    i = 0
    while i < len(raw):
        m = pat.match(raw, i)
        if m:
            if first < 0:
                first = i
            ent += 1
            token = m.group(0)
            digits = m.group(1)
            dollar += token.count(36)
            quote += token.count(39)
            backslash += token.count(92)
            u_count += token.count(117)
            rest = token.replace(digits, b"", 1)
            zero += rest.count(48)
            one += rest.count(49)
            for c in digits:
                hex_count += 1
                dist[int(chr(c), 16)] += 1
            i = m.end()
        else:
            i += 1
    other = len(raw) - dollar - quote \
        - backslash - u_count - zero - one \
        - hex_count
    return (dollar, quote, backslash, u_count,
            zero, one, ent, first, hex_count,
            tuple(dist), other)


def _shell_encode_raw(data, mode, line_size, eol):
    raw = _shell_body_raw(data, mode)
    (dollar, quote, backslash, u_count,
     zero, one, ent, first, hex_count, dist,
     other) = _shell_scan(raw, mode)
    if line_size:
        lines = [raw[i:i + line_size]
                 for i in range(0, len(raw),
                                line_size)]
    else:
        lines = [raw] if raw else []
    pad_count = len(lines) - 1 if lines else 0
    body = eol.join(lines)
    encoded_chars = len(raw)
    phys = [len(r) for r in lines]
    stats = (dollar, quote, backslash, u_count,
             zero, one, ent, first, pad_count,
             encoded_chars,
             max(phys) if phys else 0,
             round(sum(phys) / len(phys), 12)
             if phys else 0.0,
             hex_count, dist, other)
    return body, encoded_chars, stats, lines


def _shell_encode(payload, alphabet_mode,
                  line_size, eol):
    data = payload
    if alphabet_mode == "check":
        digest = hashlib.sha256(
            hashlib.sha256(payload).digest()
            ).digest()
        data = payload + digest[:4]
    return _shell_encode_raw(data, alphabet_mode,
                             line_size, eol)


def _shell_decode_body(body, mode, line_size,
                       eol, line_lens):
    if not body:
        return b"" if not line_lens else None
    contents = []
    pos = 0
    for idx, ln in enumerate(line_lens):
        content = body[pos:pos + ln]
        if len(content) != ln:
            return None
        pos += ln
        contents.append(content)
        if eol:
            if body[pos:pos + len(eol)] != eol:
                return None
            pos += len(eol)
    if pos != len(body):
        return None
    for row in contents:
        if line_size and len(row) > line_size:
            return None
        if mode != "chrprint" and \
                row[-1:] in (b" ", b"\t"):
            return None
    text = b"".join(contents)
    if any(c >= 128 for c in text):
        return None
    out = bytearray()
    i = 0
    pat = _shell_pattern(mode)
    while i < len(text):
        m = pat.match(text, i)
        if m:
            if mode in ("regexesc", "jsesc",
                        "cssesc", "hent"):
                value = int(m.group(1), 16) \
                    - 0x100
            elif mode == "octal":
                value = int(m.group(1), 8)
            else:
                value = int(m.group(1), 16)
            if value < 0 or value > 255:
                return None
            out.append(value)
            i = m.end()
        elif mode == "chrprint":
            c = text[i]
            if not (0x20 <= c <= 0x7E) or \
                    c in (36, 39, 92):
                return None
            out.append(c)
            i += 1
        else:
            return None
    back = bytes(out)
    again, _c, _s, _l = _shell_encode_raw(
        back, mode, line_size, eol)
    expect = again + (eol if _l else b"")
    if expect != body:
        return None
    return back


def shell_core(seq, line_size=64,
                alphabet_mode="primary",
                padding_mode="primary",
                line_mode="crlf",
                label_mode="primary",
                container_mode="primary",
                data_mode="wlit"):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    if label_mode == "lower":
        member_name = "identifiers"
    elif label_mode == "longer":
        member_name = "IDENTIFIERS DATA"
    else:
        member_name = "IDENTIFIERS"
    dict_bytes = 0
    if data_mode == "byte8":
        data_bits = 8 * n
        data_bytes = n
        payload = bytes(index[x] % 256 for x in seq)
        byte_pad = 0
    elif data_mode == "utf8":
        payload = "".join(
            str(x) + "\n" for x in seq).encode()
        data_bytes = len(payload)
        data_bits = 8 * data_bytes
        byte_pad = 0
    elif data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
        data_bits = n * wlit
        sym_bytes = (data_bits + 7) // 8
        data_bytes = dict_bytes + sym_bytes
        dictionary = b"".join(
            str(x).encode() + b"\n"
            for x in distinct)
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            sym = (packed << (
                sym_bytes * 8 - data_bits)
                ).to_bytes(sym_bytes, "big") \
                if sym_bytes else b""
        else:
            sym = bytes(sym_bytes)
        payload = dictionary + sym
        byte_pad = sym_bytes * 8 - data_bits
    else:
        data_bits = n * wlit
        data_bytes = (data_bits + 7) // 8
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            payload = (packed << (
                data_bytes * 8 - data_bits)
                ).to_bytes(data_bytes, "big") \
                if data_bytes else b""
        else:
            payload = bytes(data_bytes)
        byte_pad = data_bytes * 8 - data_bits
    eol = b"\r\n" if line_mode == "crlf" else b"\n"
    if container_mode == "crlfs_excluded":
        eol = b""
    if label_mode == "lower":
        header_text = (
            f"-----begin {member_name}-----")
        footer_text = (
            f"-----end {member_name}-----")
    else:
        header_text = (
            f"-----BEGIN {member_name}-----")
        footer_text = (
            f"-----END {member_name}-----")
    header_line = header_text.encode() + eol
    footer_line = footer_text.encode() + eol
    encoded, data_chars, stats, lines = \
        _shell_encode(payload, alphabet_mode,
                   line_size, eol)
    (dollar_count, quote_count, lit_count,
     u_count, zero_count, one_count,
     litws_count, escws_count, pad_count,
     _enc_chars, max_line_len, mean_line_len,
     term_count, start_pos, term_pos) = stats
    num_lines = len(lines)
    no_frame = container_mode in (
        "no_header_footer",
        "header_footer_excluded")
    frame_head = b"" if no_frame else header_line
    frame_tail = b"" if no_frame else footer_line
    body = encoded + (eol if lines else b"")
    text = frame_head + body + frame_tail
    split = {
        "header": 0 if no_frame else
            8 * len(header_text),
        "header_crlf": 0 if no_frame else
            8 * len(eol),
        "dollar_chars": 8 * dollar_count,
        "quote_chars": 8 * quote_count,
        "backslash_chars": 8 * lit_count,
        "u_chars": 8 * u_count,
        "zero_chars": 8 * zero_count,
        "one_chars": 8 * one_count,
        "hex_digit_chars": 8 * term_count,
        "other_body_chars": 8 * term_pos,
        "line_crlfs":
            8 * len(eol) * pad_count,
        "final_crlf": 8 * len(eol)
            if lines else 0,
        "footer": 0 if no_frame else
            8 * len(footer_text),
        "footer_crlf": 0 if no_frame else
            8 * len(eol)}
    total = sum(split.values())
    assert total == 8 * len(text), (total, text)
    if container_mode == "data_only":
        total = data_bits
        split = {k: 0 for k in split}
    payload_bits = data_bits
    header_bits = total - payload_bits
    ok = True
    decoded = []
    if container_mode == "data_only":
        decoded = list(seq) if data_mode != "byte8" \
            or v <= 256 else []
        ok = decoded == seq
    else:
        raw = text
        if not no_frame:
            if not raw.startswith(header_line):
                ok = False
            raw = raw[len(header_line):]
            if not raw.endswith(footer_line):
                ok = False
            raw = raw[:len(raw) - len(footer_line)] \
                if footer_line else raw
        encoded_back = raw
        if encoded_back != body:
            ok = False
        payload_back = _shell_decode_body(
            encoded_back, alphabet_mode,
            line_size, eol,
            [len(r) for r in lines])
        if payload_back is None:
            ok = False
            payload_back = b""
        expect_len = data_bytes + (
            4 if alphabet_mode == "check" else 0)
        if len(payload_back) != expect_len:
            ok = False
        if alphabet_mode == "check":
            if len(payload_back) < 4:
                ok = False
                payload_back = b""
            else:
                body, chk = (payload_back[:-4],
                             payload_back[-4:])
                digest = hashlib.sha256(
                    hashlib.sha256(body).digest()
                    ).digest()
                if chk != digest[:4]:
                    ok = False
                payload_back = body
        if payload_back != payload:
            ok = False
        if len(payload_back) != data_bytes:
            ok = False
        fork = payload_back
        if data_mode == "byte8":
            decoded = [distinct[b] if b < v else None
                       for b in fork]
        elif data_mode == "utf8":
            decoded = fork.decode().splitlines() \
                if fork else []
        elif data_mode == "dictionary":
            sym = fork[dict_bytes:]
            if wlit and n:
                packed = int.from_bytes(sym, "big")
                total_sym_bits = len(sym) * 8
                decoded = []
                for t in range(n):
                    shift = total_sym_bits \
                        - wlit * (t + 1)
                    _sym = ((packed >> shift)
                        & ((1 << wlit) - 1))
                    decoded.append(
                        distinct[_sym]
                        if _sym < v else None)
            else:
                decoded = []
        else:
            if wlit and n:
                packed = int.from_bytes(fork, "big")
                decoded = []
                for t in range(n):
                    shift = data_bytes * 8 \
                        - wlit * (t + 1)
                    _sym = ((packed >> shift)
                        & ((1 << wlit) - 1))
                    decoded.append(
                        distinct[_sym]
                        if _sym < v else None)
            else:
                decoded = []
        ok = bool(ok and decoded == seq)
    elements = []
    element_bases = []
    cumulative = 0
    for t, x in enumerate(seq):
        charge = wlit if data_mode in (
            "wlit", "dictionary") else 8
        cumulative += charge
        elements.append(
            (t + 1, 0, "literal", t + 1, 1,
             (x, index[x]), charge, cumulative))
        element_bases.append(charge)
    allocated = [0.0] * n
    if n:
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + header_bits / n
            else:
                allocated[t] = (wlit if data_mode in
                                ("wlit", "dictionary")
                                else 8) \
                    + header_bits / n
    counts = Counter()
    counts["entry"] = 1
    counts["literal"] = n
    per_entry = ((0, n, "shell", data_mode, n,
                  8 * len(header_line),
                  8 * data_bytes, byte_pad,
                  data_bytes),)
    header_vals = (
        header_text, member_name, line_size,
        alphabet_mode, line_size, data_bytes,
        num_lines, len(header_line),
        data_chars, pad_count, byte_pad,
        len(text), data_chars, num_lines,
        litws_count, len(footer_line),
        len(footer_line), len(text), line_size,
        data_mode, len(header_line), byte_pad)
    header_hex = (
        tuple(member_name.encode()),
        tuple(b"-----BEGIN"),
        tuple(str(line_size).encode()),
        tuple(header_text.encode()),
        tuple(footer_text.encode()),
        tuple(b"-----END"))
    fields = (("header", len(header_line)),
              ("data_bytes", data_bytes),
              ("lines", num_lines),
              ("encoded_chars", data_chars),
              ("line_breaks",
               pad_count),
              ("escape_count",
               litws_count),
              ("text_bytes", len(text)),
              ("dollar_count", dollar_count),
              ("quote_count", quote_count),
              ("backslash_count", lit_count),
              ("u_count", u_count),
              ("zero_count", zero_count),
              ("one_count", one_count),
              ("first_escape_pos",
               escws_count),
              ("max_line_len", max_line_len),
              ("mean_line_len",
               mean_line_len),
              ("hex_digit_count",
               term_count),
              ("hex_digit_distribution",
               start_pos),
              ("other_body_chars",
               term_pos),
              ("body_chars", data_chars))
    return {"total": total, "header": header_bits,
            "preamble": header_bits,
            "payload": payload_bits,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": Counter(seq),
            "split": split,
            "chunks": 1,
            "chunk_size": line_size,
            "window": line_size,
            "per_chunk": per_entry,
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits": 8 * data_bytes,
            "packed_bytes": data_bytes,
            "metadata": {"bytes": len(text),
                         "pack": 1,
                         "unpack": 2,
                         "files": 1,
                         "name_bytes":
                             len(member_name)},
            "lit_bits": data_bits,
            "rep_bits": byte_pad,
            "exp_bits": 8 * pad_count,
            "uncomp_bits": 8 * dict_bytes,
            "files": 1,
            "extra_n": 0,
            "archive_blocks": 2,
            "fixed": header_bits,
            "covering_counts": Counter(seq),
            "covered_counts": Counter(),
            "distinct": distinct,
            "check": len(text),
            "check_hex": tuple(
                member_name.encode()),
            "data_bytes": data_bytes,
            "data_padded_bytes":
                data_bytes + pad_count,
            "total_bytes": total // 8
            if container_mode != "data_only"
            else data_bytes,
            "trailer": 0,
            "subtotal_bytes":
                data_bytes + pad_count,
            "archive_pad_bytes": pad_count,
            "archive_block": 2,
            "dict_bytes": dict_bytes,
            "header_vals": header_vals,
            "header_hex": header_hex,
            "trailer_vals": (num_lines,
                             data_chars,
                             pad_count,
                             data_chars),
            "trailer_hex": (
                tuple(footer_line),
                tuple(member_name.encode())),
            "magic": ("-----BEGIN",),
            "namesize": len(member_name),
            "mode": line_size,
            "header_name_padded": len(header_line),
            "trailer_padded": 0,
            "member_name": member_name,
            "end_magic": (0, len(member_name), 0),
            "fields": fields,
            "decode_ok": ok,
            "covered": len(decoded) if ok else 0,
            "consumed": total if ok else 0,
            "trailing": 0,
            "header_block": len(header_line),
            "main_block": len(header_line),
            "file_block": len(header_line),
            "archive_block_bytes":
                len(header_line) + len(footer_line),
            "dir_offset": len(header_line),
            "dir_length": num_lines,
            "offsets": (len(header_line),),
            "header_bytes": header_line,
            "shell_text": text,
            "escape_chars": litws_count,
            "shell_data": payload,
            "shell_encoded": encoded}


_OCTAL_MODES = ("primary", "boundary", "check",
                "minimal", "twodigit", "chrprint")


def _octal_escape(byte, mode):
    if mode == "minimal":
        return "\\%o" % byte
    if mode == "twodigit":
        if byte < 64:
            return "\\%02o" % byte
        return "\\%03o" % byte
    if mode == "shellesc":
        return "$'\\u01%02X'" % byte
    if mode == "hexesc":
        return "\\x%02X" % byte
    if mode == "regexesc":
        return "\\x{%03X}" % (0x100 + byte)
    if mode == "jsesc":
        return "\\u{%03X}" % (0x100 + byte)
    if mode == "cssesc":
        return "\\%06X" % (0x100 + byte)
    if mode == "hent":
        return "&#x%03X;" % (0x100 + byte)
    if mode == "chrprint":
        if 0x20 <= byte <= 0x7E and byte != 92:
            return chr(byte)
        return "\\%03o" % byte
    return "\\%03o" % byte


def _octal_body_raw(data, mode):
    return "".join(
        _octal_escape(byte, mode)
        for byte in data).encode("ascii")


def _octal_pattern(mode):
    if mode == "minimal":
        return re.compile(rb"\\([0-7]{1,3})")
    if mode == "twodigit":
        return re.compile(rb"\\([0-7]{2,3})")
    if mode == "shellesc":
        return re.compile(
            rb"\$'\\u01([0-9A-F]{2})'")
    if mode == "hexesc":
        return re.compile(rb"\\x([0-9A-F]{2})")
    if mode == "regexesc":
        return re.compile(rb"\\x\{([0-9A-F]{3})\}")
    if mode == "jsesc":
        return re.compile(rb"\\u\{([0-9A-F]{3})\}")
    if mode == "cssesc":
        return re.compile(rb"\\([0-9A-F]{6})")
    if mode == "hent":
        return re.compile(rb"&#x([0-9A-F]{3});")
    return re.compile(rb"\\([0-7]{3})")


def _octal_scan(raw, mode):
    octal_mode = mode in _OCTAL_MODES
    dist = [0] * (8 if octal_mode else 16)
    ent = 0
    first = -1
    dollar = 0
    quote = 0
    backslash = 0
    u_count = 0
    x_count = 0
    octal_count = 0
    hex_count = 0
    pat = _octal_pattern(mode)
    i = 0
    while i < len(raw):
        m = pat.match(raw, i)
        if m:
            if first < 0:
                first = i
            ent += 1
            token = m.group(0)
            digits = m.group(1)
            dollar += token.count(36)
            quote += token.count(39)
            backslash += token.count(92)
            u_count += token.count(117)
            x_count += token.count(120)
            if octal_mode:
                octal_count += len(digits)
                for c in digits:
                    dist[c - 48] += 1
            else:
                hex_count += len(digits)
                for c in digits:
                    dist[int(chr(c), 16)] += 1
            i = m.end()
        else:
            i += 1
    other = len(raw) - dollar - quote \
        - backslash - u_count - x_count \
        - octal_count - hex_count
    return (dollar, quote, backslash, u_count,
            x_count, octal_count, ent, first,
            hex_count, tuple(dist), other)


def _octal_encode_raw(data, mode, line_size, eol):
    raw = _octal_body_raw(data, mode)
    (dollar, quote, backslash, u_count,
     x_count, octal_count, ent, first,
     hex_count, dist, other) = \
        _octal_scan(raw, mode)
    if mode == "boundary" and line_size:
        lines = []
        cur = b""
        for byte in data:
            tok = _octal_escape(
                byte, mode).encode("ascii")
            if cur and len(cur) + len(tok) \
                    > line_size:
                lines.append(cur)
                cur = tok
            else:
                cur += tok
        if cur or not lines:
            if cur:
                lines.append(cur)
    elif line_size:
        lines = [raw[i:i + line_size]
                 for i in range(0, len(raw),
                                line_size)]
    else:
        lines = [raw] if raw else []
    pad_count = len(lines) - 1 if lines else 0
    body = eol.join(lines)
    encoded_chars = len(raw)
    phys = [len(r) for r in lines]
    stats = (dollar, quote, backslash, u_count,
             x_count, octal_count, ent, first,
             pad_count, encoded_chars,
             max(phys) if phys else 0,
             round(sum(phys) / len(phys), 12)
             if phys else 0.0,
             hex_count, dist, other)
    return body, encoded_chars, stats, lines


def _octal_encode(payload, alphabet_mode,
                  line_size, eol):
    data = payload
    if alphabet_mode == "check":
        digest = hashlib.sha256(
            hashlib.sha256(payload).digest()
            ).digest()
        data = payload + digest[:4]
    return _octal_encode_raw(data, alphabet_mode,
                             line_size, eol)


def _octal_decode_body(body, mode, line_size,
                       eol, line_lens):
    if not body:
        return b"" if not line_lens else None
    contents = []
    pos = 0
    for idx, ln in enumerate(line_lens):
        content = body[pos:pos + ln]
        if len(content) != ln:
            return None
        pos += ln
        contents.append(content)
        if eol:
            if body[pos:pos + len(eol)] != eol:
                return None
            pos += len(eol)
    if pos != len(body):
        return None
    for row in contents:
        if line_size and len(row) > line_size:
            return None
        if mode != "chrprint" and \
                row[-1:] in (b" ", b"\t"):
            return None
    text = b"".join(contents)
    if any(c >= 128 for c in text):
        return None
    out = bytearray()
    i = 0
    pat = _octal_pattern(mode)
    while i < len(text):
        m = pat.match(text, i)
        if m:
            if mode in ("regexesc", "jsesc",
                        "cssesc", "hent"):
                value = int(m.group(1), 16) \
                    - 0x100
            elif mode in _OCTAL_MODES:
                value = int(m.group(1), 8)
            else:
                value = int(m.group(1), 16)
            if value < 0 or value > 255:
                return None
            out.append(value)
            i = m.end()
        elif mode == "chrprint":
            c = text[i]
            if not (0x20 <= c <= 0x7E) or c == 92:
                return None
            out.append(c)
            i += 1
        else:
            return None
    back = bytes(out)
    again, _c, _s, _l = _octal_encode_raw(
        back, mode, line_size, eol)
    expect = again + (eol if _l else b"")
    if expect != body:
        return None
    return back


def octal_core(seq, line_size=64,
                alphabet_mode="primary",
                padding_mode="primary",
                line_mode="crlf",
                label_mode="primary",
                container_mode="primary",
                data_mode="wlit"):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    if label_mode == "lower":
        member_name = "identifiers"
    elif label_mode == "longer":
        member_name = "IDENTIFIERS DATA"
    else:
        member_name = "IDENTIFIERS"
    dict_bytes = 0
    if data_mode == "byte8":
        data_bits = 8 * n
        data_bytes = n
        payload = bytes(index[x] % 256 for x in seq)
        byte_pad = 0
    elif data_mode == "utf8":
        payload = "".join(
            str(x) + "\n" for x in seq).encode()
        data_bytes = len(payload)
        data_bits = 8 * data_bytes
        byte_pad = 0
    elif data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
        data_bits = n * wlit
        sym_bytes = (data_bits + 7) // 8
        data_bytes = dict_bytes + sym_bytes
        dictionary = b"".join(
            str(x).encode() + b"\n"
            for x in distinct)
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            sym = (packed << (
                sym_bytes * 8 - data_bits)
                ).to_bytes(sym_bytes, "big") \
                if sym_bytes else b""
        else:
            sym = bytes(sym_bytes)
        payload = dictionary + sym
        byte_pad = sym_bytes * 8 - data_bits
    else:
        data_bits = n * wlit
        data_bytes = (data_bits + 7) // 8
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            payload = (packed << (
                data_bytes * 8 - data_bits)
                ).to_bytes(data_bytes, "big") \
                if data_bytes else b""
        else:
            payload = bytes(data_bytes)
        byte_pad = data_bytes * 8 - data_bits
    eol = b"\r\n" if line_mode == "crlf" else b"\n"
    if container_mode == "crlfs_excluded":
        eol = b""
    if label_mode == "lower":
        header_text = (
            f"-----begin {member_name}-----")
        footer_text = (
            f"-----end {member_name}-----")
    else:
        header_text = (
            f"-----BEGIN {member_name}-----")
        footer_text = (
            f"-----END {member_name}-----")
    header_line = header_text.encode() + eol
    footer_line = footer_text.encode() + eol
    encoded, data_chars, stats, lines = \
        _octal_encode(payload, alphabet_mode,
                   line_size, eol)
    (dollar_count, quote_count, lit_count,
     u_count, x_count, octal_digit_count,
     litws_count, escws_count, pad_count,
     _enc_chars, max_line_len, mean_line_len,
     term_count, start_pos, term_pos) = stats
    num_lines = len(lines)
    no_frame = container_mode in (
        "no_header_footer",
        "header_footer_excluded")
    frame_head = b"" if no_frame else header_line
    frame_tail = b"" if no_frame else footer_line
    body = encoded + (eol if lines else b"")
    text = frame_head + body + frame_tail
    split = {
        "header": 0 if no_frame else
            8 * len(header_text),
        "header_crlf": 0 if no_frame else
            8 * len(eol),
        "dollar_chars": 8 * dollar_count,
        "quote_chars": 8 * quote_count,
        "backslash_chars": 8 * lit_count,
        "u_chars": 8 * u_count,
        "x_chars": 8 * x_count,
        "octal_digit_chars":
            8 * octal_digit_count,
        "hex_digit_chars": 8 * term_count,
        "other_body_chars": 8 * term_pos,
        "line_crlfs":
            8 * len(eol) * pad_count,
        "final_crlf": 8 * len(eol)
            if lines else 0,
        "footer": 0 if no_frame else
            8 * len(footer_text),
        "footer_crlf": 0 if no_frame else
            8 * len(eol)}
    total = sum(split.values())
    assert total == 8 * len(text), (total, text)
    if container_mode == "data_only":
        total = data_bits
        split = {k: 0 for k in split}
    payload_bits = data_bits
    header_bits = total - payload_bits
    ok = True
    decoded = []
    if container_mode == "data_only":
        decoded = list(seq) if data_mode != "byte8" \
            or v <= 256 else []
        ok = decoded == seq
    else:
        raw = text
        if not no_frame:
            if not raw.startswith(header_line):
                ok = False
            raw = raw[len(header_line):]
            if not raw.endswith(footer_line):
                ok = False
            raw = raw[:len(raw) - len(footer_line)] \
                if footer_line else raw
        encoded_back = raw
        if encoded_back != body:
            ok = False
        payload_back = _octal_decode_body(
            encoded_back, alphabet_mode,
            line_size, eol,
            [len(r) for r in lines])
        if payload_back is None:
            ok = False
            payload_back = b""
        expect_len = data_bytes + (
            4 if alphabet_mode == "check" else 0)
        if len(payload_back) != expect_len:
            ok = False
        if alphabet_mode == "check":
            if len(payload_back) < 4:
                ok = False
                payload_back = b""
            else:
                body, chk = (payload_back[:-4],
                             payload_back[-4:])
                digest = hashlib.sha256(
                    hashlib.sha256(body).digest()
                    ).digest()
                if chk != digest[:4]:
                    ok = False
                payload_back = body
        if payload_back != payload:
            ok = False
        if len(payload_back) != data_bytes:
            ok = False
        fork = payload_back
        if data_mode == "byte8":
            decoded = [distinct[b] if b < v else None
                       for b in fork]
        elif data_mode == "utf8":
            decoded = fork.decode().splitlines() \
                if fork else []
        elif data_mode == "dictionary":
            sym = fork[dict_bytes:]
            if wlit and n:
                packed = int.from_bytes(sym, "big")
                total_sym_bits = len(sym) * 8
                decoded = []
                for t in range(n):
                    shift = total_sym_bits \
                        - wlit * (t + 1)
                    _sym = ((packed >> shift)
                        & ((1 << wlit) - 1))
                    decoded.append(
                        distinct[_sym]
                        if _sym < v else None)
            else:
                decoded = []
        else:
            if wlit and n:
                packed = int.from_bytes(fork, "big")
                decoded = []
                for t in range(n):
                    shift = data_bytes * 8 \
                        - wlit * (t + 1)
                    _sym = ((packed >> shift)
                        & ((1 << wlit) - 1))
                    decoded.append(
                        distinct[_sym]
                        if _sym < v else None)
            else:
                decoded = []
        ok = bool(ok and decoded == seq)
    elements = []
    element_bases = []
    cumulative = 0
    for t, x in enumerate(seq):
        charge = wlit if data_mode in (
            "wlit", "dictionary") else 8
        cumulative += charge
        elements.append(
            (t + 1, 0, "literal", t + 1, 1,
             (x, index[x]), charge, cumulative))
        element_bases.append(charge)
    allocated = [0.0] * n
    if n:
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + header_bits / n
            else:
                allocated[t] = (wlit if data_mode in
                                ("wlit", "dictionary")
                                else 8) \
                    + header_bits / n
    counts = Counter()
    counts["entry"] = 1
    counts["literal"] = n
    per_entry = ((0, n, "octal", data_mode, n,
                  8 * len(header_line),
                  8 * data_bytes, byte_pad,
                  data_bytes),)
    header_vals = (
        header_text, member_name, line_size,
        alphabet_mode, line_size, data_bytes,
        num_lines, len(header_line),
        data_chars, pad_count, byte_pad,
        len(text), data_chars, num_lines,
        litws_count, len(footer_line),
        len(footer_line), len(text), line_size,
        data_mode, len(header_line), byte_pad)
    header_hex = (
        tuple(member_name.encode()),
        tuple(b"-----BEGIN"),
        tuple(str(line_size).encode()),
        tuple(header_text.encode()),
        tuple(footer_text.encode()),
        tuple(b"-----END"))
    fields = (("header", len(header_line)),
              ("data_bytes", data_bytes),
              ("lines", num_lines),
              ("encoded_chars", data_chars),
              ("line_breaks",
               pad_count),
              ("escape_count",
               litws_count),
              ("text_bytes", len(text)),
              ("dollar_count", dollar_count),
              ("quote_count", quote_count),
              ("backslash_count", lit_count),
              ("u_count", u_count),
              ("x_count", x_count),
              ("octal_digit_count",
               octal_digit_count),
              ("first_escape_pos",
               escws_count),
              ("max_line_len", max_line_len),
              ("mean_line_len",
               mean_line_len),
              ("hex_digit_count",
               term_count),
              ("digit_distribution",
               start_pos),
              ("other_body_chars",
               term_pos),
              ("body_chars", data_chars))
    return {"total": total, "header": header_bits,
            "preamble": header_bits,
            "payload": payload_bits,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": Counter(seq),
            "split": split,
            "chunks": 1,
            "chunk_size": line_size,
            "window": line_size,
            "per_chunk": per_entry,
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits": 8 * data_bytes,
            "packed_bytes": data_bytes,
            "metadata": {"bytes": len(text),
                         "pack": 1,
                         "unpack": 2,
                         "files": 1,
                         "name_bytes":
                             len(member_name)},
            "lit_bits": data_bits,
            "rep_bits": byte_pad,
            "exp_bits": 8 * pad_count,
            "uncomp_bits": 8 * dict_bytes,
            "files": 1,
            "extra_n": 0,
            "archive_blocks": 2,
            "fixed": header_bits,
            "covering_counts": Counter(seq),
            "covered_counts": Counter(),
            "distinct": distinct,
            "check": len(text),
            "check_hex": tuple(
                member_name.encode()),
            "data_bytes": data_bytes,
            "data_padded_bytes":
                data_bytes + pad_count,
            "total_bytes": total // 8
            if container_mode != "data_only"
            else data_bytes,
            "trailer": 0,
            "subtotal_bytes":
                data_bytes + pad_count,
            "archive_pad_bytes": pad_count,
            "archive_block": 2,
            "dict_bytes": dict_bytes,
            "header_vals": header_vals,
            "header_hex": header_hex,
            "trailer_vals": (num_lines,
                             data_chars,
                             pad_count,
                             data_chars),
            "trailer_hex": (
                tuple(footer_line),
                tuple(member_name.encode())),
            "magic": ("-----BEGIN",),
            "namesize": len(member_name),
            "mode": line_size,
            "header_name_padded": len(header_line),
            "trailer_padded": 0,
            "member_name": member_name,
            "end_magic": (0, len(member_name), 0),
            "fields": fields,
            "decode_ok": ok,
            "covered": len(decoded) if ok else 0,
            "consumed": total if ok else 0,
            "trailing": 0,
            "header_block": len(header_line),
            "main_block": len(header_line),
            "file_block": len(header_line),
            "archive_block_bytes":
                len(header_line) + len(footer_line),
            "dir_offset": len(header_line),
            "dir_length": num_lines,
            "offsets": (len(header_line),),
            "header_bytes": header_line,
            "octal_text": text,
            "escape_chars": litws_count,
            "octal_data": payload,
            "octal_encoded": encoded}


_HEX_OCTAL_MODES = ("octalesc",)


def _hex_escape(byte, mode):
    if mode == "lower":
        return "\\x%02x" % byte
    if mode == "minimal":
        return "\\x%X" % byte
    if mode == "u00":
        return "\\u00%02X" % byte
    if mode == "octalesc":
        return "\\%03o" % byte
    if mode == "shellesc":
        return "$'\\u01%02X'" % byte
    if mode == "regexesc":
        return "\\x{%03X}" % (0x100 + byte)
    if mode == "jsesc":
        return "\\u{%03X}" % (0x100 + byte)
    if mode == "cssesc":
        return "\\%06X" % (0x100 + byte)
    if mode == "hent":
        return "&#x%03X;" % (0x100 + byte)
    if mode == "chrprint":
        if 0x20 <= byte <= 0x7E and byte != 92:
            return chr(byte)
        return "\\x%02X" % byte
    return "\\x%02X" % byte


def _hex_body_raw(data, mode):
    return "".join(
        _hex_escape(byte, mode)
        for byte in data).encode("ascii")


def _hex_pattern(mode):
    if mode == "lower":
        return re.compile(rb"\\x([0-9a-f]{2})")
    if mode == "minimal":
        return re.compile(rb"\\x([0-9A-F]{1,2})")
    if mode == "u00":
        return re.compile(rb"\\u00([0-9A-F]{2})")
    if mode == "octalesc":
        return re.compile(rb"\\([0-7]{3})")
    if mode == "shellesc":
        return re.compile(
            rb"\$'\\u01([0-9A-F]{2})'")
    if mode == "regexesc":
        return re.compile(rb"\\x\{([0-9A-F]{3})\}")
    if mode == "jsesc":
        return re.compile(rb"\\u\{([0-9A-F]{3})\}")
    if mode == "cssesc":
        return re.compile(rb"\\([0-9A-F]{6})")
    if mode == "hent":
        return re.compile(rb"&#x([0-9A-F]{3});")
    return re.compile(rb"\\x([0-9A-F]{2})")


def _hex_scan(raw, mode):
    octal_mode = mode in _HEX_OCTAL_MODES
    dist = [0] * (8 if octal_mode else 16)
    ent = 0
    first = -1
    dollar = 0
    quote = 0
    backslash = 0
    u_count = 0
    x_count = 0
    octal_count = 0
    hex_count = 0
    pat = _hex_pattern(mode)
    i = 0
    while i < len(raw):
        m = pat.match(raw, i)
        if m:
            if first < 0:
                first = i
            ent += 1
            token = m.group(0)
            digits = m.group(1)
            dollar += token.count(36)
            quote += token.count(39)
            backslash += token.count(92)
            u_count += token.count(117)
            x_count += token.count(120)
            if octal_mode:
                octal_count += len(digits)
                for c in digits:
                    dist[c - 48] += 1
            else:
                hex_count += len(digits)
                for c in digits:
                    dist[int(chr(c), 16)] += 1
            i = m.end()
        else:
            i += 1
    other = len(raw) - dollar - quote \
        - backslash - u_count - x_count \
        - octal_count - hex_count
    return (dollar, quote, backslash, u_count,
            x_count, octal_count, ent, first,
            hex_count, tuple(dist), other)


def _hex_encode_raw(data, mode, line_size, eol):
    raw = _hex_body_raw(data, mode)
    (dollar, quote, backslash, u_count,
     x_count, octal_count, ent, first,
     hex_count, dist, other) = \
        _hex_scan(raw, mode)
    if mode == "boundary" and line_size:
        lines = []
        cur = b""
        for byte in data:
            tok = _hex_escape(
                byte, mode).encode("ascii")
            if cur and len(cur) + len(tok) \
                    > line_size:
                lines.append(cur)
                cur = tok
            else:
                cur += tok
        if cur or not lines:
            if cur:
                lines.append(cur)
    elif line_size:
        lines = [raw[i:i + line_size]
                 for i in range(0, len(raw),
                                line_size)]
    else:
        lines = [raw] if raw else []
    pad_count = len(lines) - 1 if lines else 0
    body = eol.join(lines)
    encoded_chars = len(raw)
    phys = [len(r) for r in lines]
    stats = (dollar, quote, backslash, u_count,
             x_count, octal_count, ent, first,
             pad_count, encoded_chars,
             max(phys) if phys else 0,
             round(sum(phys) / len(phys), 12)
             if phys else 0.0,
             hex_count, dist, other)
    return body, encoded_chars, stats, lines


def _hex_encode(payload, alphabet_mode,
                line_size, eol):
    data = payload
    if alphabet_mode == "check":
        digest = hashlib.sha256(
            hashlib.sha256(payload).digest()
            ).digest()
        data = payload + digest[:4]
    return _hex_encode_raw(data, alphabet_mode,
                           line_size, eol)


def _hex_decode_body(body, mode, line_size,
                     eol, line_lens):
    if not body:
        return b"" if not line_lens else None
    contents = []
    pos = 0
    for idx, ln in enumerate(line_lens):
        content = body[pos:pos + ln]
        if len(content) != ln:
            return None
        pos += ln
        contents.append(content)
        if eol:
            if body[pos:pos + len(eol)] != eol:
                return None
            pos += len(eol)
    if pos != len(body):
        return None
    for row in contents:
        if line_size and len(row) > line_size:
            return None
        if mode != "chrprint" and \
                row[-1:] in (b" ", b"\t"):
            return None
    text = b"".join(contents)
    if any(c >= 128 for c in text):
        return None
    out = bytearray()
    i = 0
    pat = _hex_pattern(mode)
    while i < len(text):
        m = pat.match(text, i)
        if m:
            if mode in ("regexesc", "jsesc",
                        "cssesc", "hent"):
                value = int(m.group(1), 16) \
                    - 0x100
            elif mode in _HEX_OCTAL_MODES:
                value = int(m.group(1), 8)
            else:
                value = int(m.group(1), 16)
            if value < 0 or value > 255:
                return None
            out.append(value)
            i = m.end()
        elif mode == "chrprint":
            c = text[i]
            if not (0x20 <= c <= 0x7E) or c == 92:
                return None
            out.append(c)
            i += 1
        else:
            return None
    back = bytes(out)
    again, _c, _s, _l = _hex_encode_raw(
        back, mode, line_size, eol)
    expect = again + (eol if _l else b"")
    if expect != body:
        return None
    return back


def hex_core(seq, line_size=64,
                alphabet_mode="primary",
                padding_mode="primary",
                line_mode="crlf",
                label_mode="primary",
                container_mode="primary",
                data_mode="wlit"):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    if label_mode == "lower":
        member_name = "identifiers"
    elif label_mode == "longer":
        member_name = "IDENTIFIERS DATA"
    else:
        member_name = "IDENTIFIERS"
    dict_bytes = 0
    if data_mode == "byte8":
        data_bits = 8 * n
        data_bytes = n
        payload = bytes(index[x] % 256 for x in seq)
        byte_pad = 0
    elif data_mode == "utf8":
        payload = "".join(
            str(x) + "\n" for x in seq).encode()
        data_bytes = len(payload)
        data_bits = 8 * data_bytes
        byte_pad = 0
    elif data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
        data_bits = n * wlit
        sym_bytes = (data_bits + 7) // 8
        data_bytes = dict_bytes + sym_bytes
        dictionary = b"".join(
            str(x).encode() + b"\n"
            for x in distinct)
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            sym = (packed << (
                sym_bytes * 8 - data_bits)
                ).to_bytes(sym_bytes, "big") \
                if sym_bytes else b""
        else:
            sym = bytes(sym_bytes)
        payload = dictionary + sym
        byte_pad = sym_bytes * 8 - data_bits
    else:
        data_bits = n * wlit
        data_bytes = (data_bits + 7) // 8
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            payload = (packed << (
                data_bytes * 8 - data_bits)
                ).to_bytes(data_bytes, "big") \
                if data_bytes else b""
        else:
            payload = bytes(data_bytes)
        byte_pad = data_bytes * 8 - data_bits
    eol = b"\r\n" if line_mode == "crlf" else b"\n"
    if container_mode == "crlfs_excluded":
        eol = b""
    if label_mode == "lower":
        header_text = (
            f"-----begin {member_name}-----")
        footer_text = (
            f"-----end {member_name}-----")
    else:
        header_text = (
            f"-----BEGIN {member_name}-----")
        footer_text = (
            f"-----END {member_name}-----")
    header_line = header_text.encode() + eol
    footer_line = footer_text.encode() + eol
    encoded, data_chars, stats, lines = \
        _hex_encode(payload, alphabet_mode,
                   line_size, eol)
    (dollar_count, quote_count, lit_count,
     u_count, x_count, octal_digit_count,
     litws_count, escws_count, pad_count,
     _enc_chars, max_line_len, mean_line_len,
     term_count, start_pos, term_pos) = stats
    num_lines = len(lines)
    no_frame = container_mode in (
        "no_header_footer",
        "header_footer_excluded")
    frame_head = b"" if no_frame else header_line
    frame_tail = b"" if no_frame else footer_line
    body = encoded + (eol if lines else b"")
    text = frame_head + body + frame_tail
    split = {
        "header": 0 if no_frame else
            8 * len(header_text),
        "header_crlf": 0 if no_frame else
            8 * len(eol),
        "dollar_chars": 8 * dollar_count,
        "quote_chars": 8 * quote_count,
        "backslash_chars": 8 * lit_count,
        "u_chars": 8 * u_count,
        "x_chars": 8 * x_count,
        "octal_digit_chars":
            8 * octal_digit_count,
        "hex_digit_chars": 8 * term_count,
        "other_body_chars": 8 * term_pos,
        "line_crlfs":
            8 * len(eol) * pad_count,
        "final_crlf": 8 * len(eol)
            if lines else 0,
        "footer": 0 if no_frame else
            8 * len(footer_text),
        "footer_crlf": 0 if no_frame else
            8 * len(eol)}
    total = sum(split.values())
    assert total == 8 * len(text), (total, text)
    if container_mode == "data_only":
        total = data_bits
        split = {k: 0 for k in split}
    payload_bits = data_bits
    header_bits = total - payload_bits
    ok = True
    decoded = []
    if container_mode == "data_only":
        decoded = list(seq) if data_mode != "byte8" \
            or v <= 256 else []
        ok = decoded == seq
    else:
        raw = text
        if not no_frame:
            if not raw.startswith(header_line):
                ok = False
            raw = raw[len(header_line):]
            if not raw.endswith(footer_line):
                ok = False
            raw = raw[:len(raw) - len(footer_line)] \
                if footer_line else raw
        encoded_back = raw
        if encoded_back != body:
            ok = False
        payload_back = _hex_decode_body(
            encoded_back, alphabet_mode,
            line_size, eol,
            [len(r) for r in lines])
        if payload_back is None:
            ok = False
            payload_back = b""
        expect_len = data_bytes + (
            4 if alphabet_mode == "check" else 0)
        if len(payload_back) != expect_len:
            ok = False
        if alphabet_mode == "check":
            if len(payload_back) < 4:
                ok = False
                payload_back = b""
            else:
                body, chk = (payload_back[:-4],
                             payload_back[-4:])
                digest = hashlib.sha256(
                    hashlib.sha256(body).digest()
                    ).digest()
                if chk != digest[:4]:
                    ok = False
                payload_back = body
        if payload_back != payload:
            ok = False
        if len(payload_back) != data_bytes:
            ok = False
        fork = payload_back
        if data_mode == "byte8":
            decoded = [distinct[b] if b < v else None
                       for b in fork]
        elif data_mode == "utf8":
            decoded = fork.decode().splitlines() \
                if fork else []
        elif data_mode == "dictionary":
            sym = fork[dict_bytes:]
            if wlit and n:
                packed = int.from_bytes(sym, "big")
                total_sym_bits = len(sym) * 8
                decoded = []
                for t in range(n):
                    shift = total_sym_bits \
                        - wlit * (t + 1)
                    _sym = ((packed >> shift)
                        & ((1 << wlit) - 1))
                    decoded.append(
                        distinct[_sym]
                        if _sym < v else None)
            else:
                decoded = []
        else:
            if wlit and n:
                packed = int.from_bytes(fork, "big")
                decoded = []
                for t in range(n):
                    shift = data_bytes * 8 \
                        - wlit * (t + 1)
                    _sym = ((packed >> shift)
                        & ((1 << wlit) - 1))
                    decoded.append(
                        distinct[_sym]
                        if _sym < v else None)
            else:
                decoded = []
        ok = bool(ok and decoded == seq)
    elements = []
    element_bases = []
    cumulative = 0
    for t, x in enumerate(seq):
        charge = wlit if data_mode in (
            "wlit", "dictionary") else 8
        cumulative += charge
        elements.append(
            (t + 1, 0, "literal", t + 1, 1,
             (x, index[x]), charge, cumulative))
        element_bases.append(charge)
    allocated = [0.0] * n
    if n:
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + header_bits / n
            else:
                allocated[t] = (wlit if data_mode in
                                ("wlit", "dictionary")
                                else 8) \
                    + header_bits / n
    counts = Counter()
    counts["entry"] = 1
    counts["literal"] = n
    per_entry = ((0, n, "hex", data_mode, n,
                  8 * len(header_line),
                  8 * data_bytes, byte_pad,
                  data_bytes),)
    header_vals = (
        header_text, member_name, line_size,
        alphabet_mode, line_size, data_bytes,
        num_lines, len(header_line),
        data_chars, pad_count, byte_pad,
        len(text), data_chars, num_lines,
        litws_count, len(footer_line),
        len(footer_line), len(text), line_size,
        data_mode, len(header_line), byte_pad)
    header_hex = (
        tuple(member_name.encode()),
        tuple(b"-----BEGIN"),
        tuple(str(line_size).encode()),
        tuple(header_text.encode()),
        tuple(footer_text.encode()),
        tuple(b"-----END"))
    fields = (("header", len(header_line)),
              ("data_bytes", data_bytes),
              ("lines", num_lines),
              ("encoded_chars", data_chars),
              ("line_breaks",
               pad_count),
              ("escape_count",
               litws_count),
              ("text_bytes", len(text)),
              ("dollar_count", dollar_count),
              ("quote_count", quote_count),
              ("backslash_count", lit_count),
              ("u_count", u_count),
              ("x_count", x_count),
              ("octal_digit_count",
               octal_digit_count),
              ("first_escape_pos",
               escws_count),
              ("max_line_len", max_line_len),
              ("mean_line_len",
               mean_line_len),
              ("hex_digit_count",
               term_count),
              ("digit_distribution",
               start_pos),
              ("other_body_chars",
               term_pos),
              ("body_chars", data_chars))
    return {"total": total, "header": header_bits,
            "preamble": header_bits,
            "payload": payload_bits,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": Counter(seq),
            "split": split,
            "chunks": 1,
            "chunk_size": line_size,
            "window": line_size,
            "per_chunk": per_entry,
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits": 8 * data_bytes,
            "packed_bytes": data_bytes,
            "metadata": {"bytes": len(text),
                         "pack": 1,
                         "unpack": 2,
                         "files": 1,
                         "name_bytes":
                             len(member_name)},
            "lit_bits": data_bits,
            "rep_bits": byte_pad,
            "exp_bits": 8 * pad_count,
            "uncomp_bits": 8 * dict_bytes,
            "files": 1,
            "extra_n": 0,
            "archive_blocks": 2,
            "fixed": header_bits,
            "covering_counts": Counter(seq),
            "covered_counts": Counter(),
            "distinct": distinct,
            "check": len(text),
            "check_hex": tuple(
                member_name.encode()),
            "data_bytes": data_bytes,
            "data_padded_bytes":
                data_bytes + pad_count,
            "total_bytes": total // 8
            if container_mode != "data_only"
            else data_bytes,
            "trailer": 0,
            "subtotal_bytes":
                data_bytes + pad_count,
            "archive_pad_bytes": pad_count,
            "archive_block": 2,
            "dict_bytes": dict_bytes,
            "header_vals": header_vals,
            "header_hex": header_hex,
            "trailer_vals": (num_lines,
                             data_chars,
                             pad_count,
                             data_chars),
            "trailer_hex": (
                tuple(footer_line),
                tuple(member_name.encode())),
            "magic": ("-----BEGIN",),
            "namesize": len(member_name),
            "mode": line_size,
            "header_name_padded": len(header_line),
            "trailer_padded": 0,
            "member_name": member_name,
            "end_magic": (0, len(member_name), 0),
            "fields": fields,
            "decode_ok": ok,
            "covered": len(decoded) if ok else 0,
            "consumed": total if ok else 0,
            "trailing": 0,
            "header_block": len(header_line),
            "main_block": len(header_line),
            "file_block": len(header_line),
            "archive_block_bytes":
                len(header_line) + len(footer_line),
            "dir_offset": len(header_line),
            "dir_length": num_lines,
            "offsets": (len(header_line),),
            "header_bytes": header_line,
            "hex_text": text,
            "escape_chars": litws_count,
            "hex_data": payload,
            "hex_encoded": encoded}


_BINARY_MODES = ("primary", "boundary", "check",
                 "minimal", "prefix0b", "grouped",
                 "chrprint")
_BINARY_OCTAL_MODES = ("octalesc",)


def _binary_escape(byte, mode):
    if mode == "minimal":
        return "\\b" + format(byte, "b")
    if mode == "prefix0b":
        return "0b" + format(byte, "08b")
    if mode == "grouped":
        bits = format(byte, "08b")
        return "\\b" + bits[:4] + "_" + bits[4:]
    if mode == "hexesc":
        return "\\x%02X" % byte
    if mode == "octalesc":
        return "\\%03o" % byte
    if mode == "shellesc":
        return "$'\\u01%02X'" % byte
    if mode == "regexesc":
        return "\\x{%03X}" % (0x100 + byte)
    if mode == "jsesc":
        return "\\u{%03X}" % (0x100 + byte)
    if mode == "cssesc":
        return "\\%06X" % (0x100 + byte)
    if mode == "hent":
        return "&#x%03X;" % (0x100 + byte)
    if mode == "chrprint":
        if 0x20 <= byte <= 0x7E and byte != 92:
            return chr(byte)
        return "\\b" + format(byte, "08b")
    return "\\b" + format(byte, "08b")


def _binary_body_raw(data, mode):
    return "".join(
        _binary_escape(byte, mode)
        for byte in data).encode("ascii")


def _binary_pattern(mode):
    if mode == "minimal":
        return re.compile(rb"\\b([01]{1,8})")
    if mode == "prefix0b":
        return re.compile(rb"0b([01]{8})")
    if mode == "grouped":
        return re.compile(
            rb"\\b([01]{4})_([01]{4})")
    if mode == "hexesc":
        return re.compile(rb"\\x([0-9A-F]{2})")
    if mode == "octalesc":
        return re.compile(rb"\\([0-7]{3})")
    if mode == "shellesc":
        return re.compile(
            rb"\$'\\u01([0-9A-F]{2})'")
    if mode == "regexesc":
        return re.compile(rb"\\x\{([0-9A-F]{3})\}")
    if mode == "jsesc":
        return re.compile(rb"\\u\{([0-9A-F]{3})\}")
    if mode == "cssesc":
        return re.compile(rb"\\([0-9A-F]{6})")
    if mode == "hent":
        return re.compile(rb"&#x([0-9A-F]{3});")
    return re.compile(rb"\\b([01]{8})")


def _binary_digits(m, mode):
    if mode == "grouped":
        return m.group(1) + m.group(2)
    return m.group(1)


def _binary_scan(raw, mode):
    binary_mode = mode in _BINARY_MODES
    octal_mode = mode in _BINARY_OCTAL_MODES
    if binary_mode:
        dist = [0] * 2
    elif octal_mode:
        dist = [0] * 8
    else:
        dist = [0] * 16
    ent = 0
    first = -1
    b_count = 0
    one_count = 0
    backslash = 0
    zero_count = 0
    x_count = 0
    octal_count = 0
    hex_count = 0
    binary_count = 0
    pat = _binary_pattern(mode)
    i = 0
    while i < len(raw):
        m = pat.match(raw, i)
        if m:
            if first < 0:
                first = i
            ent += 1
            token = m.group(0)
            digits = _binary_digits(m, mode)
            b_count += token.count(98)
            backslash += token.count(92)
            x_count += token.count(120)
            if binary_mode:
                binary_count += len(digits)
                zero_count += digits.count(48)
                one_count += digits.count(49)
                dist[0] += digits.count(48)
                dist[1] += digits.count(49)
            elif octal_mode:
                octal_count += len(digits)
                for c in digits:
                    dist[c - 48] += 1
            else:
                hex_count += len(digits)
                for c in digits:
                    dist[int(chr(c), 16)] += 1
            i = m.end()
        else:
            i += 1
    other = len(raw) - b_count - one_count \
        - backslash - zero_count - x_count \
        - octal_count - hex_count
    return (b_count, one_count, backslash,
            zero_count, x_count, octal_count,
            ent, first, hex_count, tuple(dist),
            other, binary_count)


def _binary_encode_raw(data, mode, line_size, eol):
    raw = _binary_body_raw(data, mode)
    (b_count, one_count, backslash, zero_count,
     x_count, octal_count, ent, first,
     hex_count, dist, other, binary_count) = \
        _binary_scan(raw, mode)
    if mode == "boundary" and line_size:
        lines = []
        cur = b""
        for byte in data:
            tok = _binary_escape(
                byte, mode).encode("ascii")
            if cur and len(cur) + len(tok) \
                    > line_size:
                lines.append(cur)
                cur = tok
            else:
                cur += tok
        if cur:
            lines.append(cur)
    elif line_size:
        lines = [raw[i:i + line_size]
                 for i in range(0, len(raw),
                                line_size)]
    else:
        lines = [raw] if raw else []
    pad_count = len(lines) - 1 if lines else 0
    body = eol.join(lines)
    encoded_chars = len(raw)
    phys = [len(r) for r in lines]
    stats = (b_count, one_count, backslash,
             zero_count, x_count, octal_count,
             ent, first, pad_count, encoded_chars,
             max(phys) if phys else 0,
             round(sum(phys) / len(phys), 12)
             if phys else 0.0,
             hex_count, dist, other, binary_count)
    return body, encoded_chars, stats, lines


def _binary_encode(payload, alphabet_mode,
                   line_size, eol):
    data = payload
    if alphabet_mode == "check":
        digest = hashlib.sha256(
            hashlib.sha256(payload).digest()
            ).digest()
        data = payload + digest[:4]
    return _binary_encode_raw(data, alphabet_mode,
                              line_size, eol)


def _binary_decode_body(body, mode, line_size,
                        eol, line_lens):
    if not body:
        return b"" if not line_lens else None
    contents = []
    pos = 0
    for idx, ln in enumerate(line_lens):
        content = body[pos:pos + ln]
        if len(content) != ln:
            return None
        pos += ln
        contents.append(content)
        if eol:
            if body[pos:pos + len(eol)] != eol:
                return None
            pos += len(eol)
    if pos != len(body):
        return None
    for row in contents:
        if line_size and len(row) > line_size:
            return None
        if mode != "chrprint" and \
                row[-1:] in (b" ", b"\t"):
            return None
    text = b"".join(contents)
    if any(c >= 128 for c in text):
        return None
    out = bytearray()
    i = 0
    pat = _binary_pattern(mode)
    while i < len(text):
        m = pat.match(text, i)
        if m:
            digits = _binary_digits(m, mode)
            if mode in _BINARY_MODES:
                value = int(digits, 2)
            elif mode in ("regexesc", "jsesc",
                          "cssesc", "hent"):
                value = int(digits, 16) - 0x100
            elif mode in _BINARY_OCTAL_MODES:
                value = int(digits, 8)
            else:
                value = int(digits, 16)
            if value < 0 or value > 255:
                return None
            out.append(value)
            i = m.end()
        elif mode == "chrprint":
            c = text[i]
            if not (0x20 <= c <= 0x7E) or c == 92:
                return None
            out.append(c)
            i += 1
        else:
            return None
    back = bytes(out)
    again, _c, _s, _l = _binary_encode_raw(
        back, mode, line_size, eol)
    expect = again + (eol if _l else b"")
    if expect != body:
        return None
    return back


def binary_core(seq, line_size=64,
                alphabet_mode="primary",
                padding_mode="primary",
                line_mode="crlf",
                label_mode="primary",
                container_mode="primary",
                data_mode="wlit"):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    if label_mode == "lower":
        member_name = "identifiers"
    elif label_mode == "longer":
        member_name = "IDENTIFIERS DATA"
    else:
        member_name = "IDENTIFIERS"
    dict_bytes = 0
    if data_mode == "byte8":
        data_bits = 8 * n
        data_bytes = n
        payload = bytes(index[x] % 256 for x in seq)
        byte_pad = 0
    elif data_mode == "utf8":
        payload = "".join(
            str(x) + "\n" for x in seq).encode()
        data_bytes = len(payload)
        data_bits = 8 * data_bytes
        byte_pad = 0
    elif data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
        data_bits = n * wlit
        sym_bytes = (data_bits + 7) // 8
        data_bytes = dict_bytes + sym_bytes
        dictionary = b"".join(
            str(x).encode() + b"\n"
            for x in distinct)
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            sym = (packed << (
                sym_bytes * 8 - data_bits)
                ).to_bytes(sym_bytes, "big") \
                if sym_bytes else b""
        else:
            sym = bytes(sym_bytes)
        payload = dictionary + sym
        byte_pad = sym_bytes * 8 - data_bits
    else:
        data_bits = n * wlit
        data_bytes = (data_bits + 7) // 8
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            payload = (packed << (
                data_bytes * 8 - data_bits)
                ).to_bytes(data_bytes, "big") \
                if data_bytes else b""
        else:
            payload = bytes(data_bytes)
        byte_pad = data_bytes * 8 - data_bits
    eol = b"\r\n" if line_mode == "crlf" else b"\n"
    if container_mode == "crlfs_excluded":
        eol = b""
    if label_mode == "lower":
        header_text = (
            f"-----begin {member_name}-----")
        footer_text = (
            f"-----end {member_name}-----")
    else:
        header_text = (
            f"-----BEGIN {member_name}-----")
        footer_text = (
            f"-----END {member_name}-----")
    header_line = header_text.encode() + eol
    footer_line = footer_text.encode() + eol
    encoded, data_chars, stats, lines = \
        _binary_encode(payload, alphabet_mode,
                   line_size, eol)
    (b_count, one_count, lit_count,
     zero_count, x_count, octal_digit_count,
     litws_count, escws_count, pad_count,
     _enc_chars, max_line_len, mean_line_len,
     term_count, start_pos, term_pos,
     binary_digit_count) = stats
    num_lines = len(lines)
    no_frame = container_mode in (
        "no_header_footer",
        "header_footer_excluded")
    frame_head = b"" if no_frame else header_line
    frame_tail = b"" if no_frame else footer_line
    body = encoded + (eol if lines else b"")
    text = frame_head + body + frame_tail
    split = {
        "header": 0 if no_frame else
            8 * len(header_text),
        "header_crlf": 0 if no_frame else
            8 * len(eol),
        "b_chars": 8 * b_count,
        "one_bit_chars": 8 * one_count,
        "backslash_chars": 8 * lit_count,
        "zero_bit_chars": 8 * zero_count,
        "x_chars": 8 * x_count,
        "octal_digit_chars":
            8 * octal_digit_count,
        "hex_digit_chars": 8 * term_count,
        "other_body_chars": 8 * term_pos,
        "line_crlfs":
            8 * len(eol) * pad_count,
        "final_crlf": 8 * len(eol)
            if lines else 0,
        "footer": 0 if no_frame else
            8 * len(footer_text),
        "footer_crlf": 0 if no_frame else
            8 * len(eol)}
    total = sum(split.values())
    assert total == 8 * len(text), (total, text)
    if container_mode == "data_only":
        total = data_bits
        split = {k: 0 for k in split}
    payload_bits = data_bits
    header_bits = total - payload_bits
    ok = True
    decoded = []
    if container_mode == "data_only":
        decoded = list(seq) if data_mode != "byte8" \
            or v <= 256 else []
        ok = decoded == seq
    else:
        raw = text
        if not no_frame:
            if not raw.startswith(header_line):
                ok = False
            raw = raw[len(header_line):]
            if not raw.endswith(footer_line):
                ok = False
            raw = raw[:len(raw) - len(footer_line)] \
                if footer_line else raw
        encoded_back = raw
        if encoded_back != body:
            ok = False
        payload_back = _binary_decode_body(
            encoded_back, alphabet_mode,
            line_size, eol,
            [len(r) for r in lines])
        if payload_back is None:
            ok = False
            payload_back = b""
        expect_len = data_bytes + (
            4 if alphabet_mode == "check" else 0)
        if len(payload_back) != expect_len:
            ok = False
        if alphabet_mode == "check":
            if len(payload_back) < 4:
                ok = False
                payload_back = b""
            else:
                body, chk = (payload_back[:-4],
                             payload_back[-4:])
                digest = hashlib.sha256(
                    hashlib.sha256(body).digest()
                    ).digest()
                if chk != digest[:4]:
                    ok = False
                payload_back = body
        if payload_back != payload:
            ok = False
        if len(payload_back) != data_bytes:
            ok = False
        fork = payload_back
        if data_mode == "byte8":
            decoded = [distinct[b] if b < v else None
                       for b in fork]
        elif data_mode == "utf8":
            decoded = fork.decode().splitlines() \
                if fork else []
        elif data_mode == "dictionary":
            sym = fork[dict_bytes:]
            if wlit and n:
                packed = int.from_bytes(sym, "big")
                total_sym_bits = len(sym) * 8
                decoded = []
                for t in range(n):
                    shift = total_sym_bits \
                        - wlit * (t + 1)
                    _sym = ((packed >> shift)
                        & ((1 << wlit) - 1))
                    decoded.append(
                        distinct[_sym]
                        if _sym < v else None)
            else:
                decoded = []
        else:
            if wlit and n:
                packed = int.from_bytes(fork, "big")
                decoded = []
                for t in range(n):
                    shift = data_bytes * 8 \
                        - wlit * (t + 1)
                    _sym = ((packed >> shift)
                        & ((1 << wlit) - 1))
                    decoded.append(
                        distinct[_sym]
                        if _sym < v else None)
            else:
                decoded = []
        ok = bool(ok and decoded == seq)
    elements = []
    element_bases = []
    cumulative = 0
    for t, x in enumerate(seq):
        charge = wlit if data_mode in (
            "wlit", "dictionary") else 8
        cumulative += charge
        elements.append(
            (t + 1, 0, "literal", t + 1, 1,
             (x, index[x]), charge, cumulative))
        element_bases.append(charge)
    allocated = [0.0] * n
    if n:
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + header_bits / n
            else:
                allocated[t] = (wlit if data_mode in
                                ("wlit", "dictionary")
                                else 8) \
                    + header_bits / n
    counts = Counter()
    counts["entry"] = 1
    counts["literal"] = n
    per_entry = ((0, n, "binary", data_mode, n,
                  8 * len(header_line),
                  8 * data_bytes, byte_pad,
                  data_bytes),)
    header_vals = (
        header_text, member_name, line_size,
        alphabet_mode, line_size, data_bytes,
        num_lines, len(header_line),
        data_chars, pad_count, byte_pad,
        len(text), data_chars, num_lines,
        litws_count, len(footer_line),
        len(footer_line), len(text), line_size,
        data_mode, len(header_line), byte_pad)
    header_hex = (
        tuple(member_name.encode()),
        tuple(b"-----BEGIN"),
        tuple(str(line_size).encode()),
        tuple(header_text.encode()),
        tuple(footer_text.encode()),
        tuple(b"-----END"))
    fields = (("header", len(header_line)),
              ("data_bytes", data_bytes),
              ("lines", num_lines),
              ("encoded_chars", data_chars),
              ("line_breaks",
               pad_count),
              ("escape_count",
               litws_count),
              ("text_bytes", len(text)),
              ("b_count", b_count),
              ("one_count", one_count),
              ("backslash_count", lit_count),
              ("zero_count", zero_count),
              ("x_count", x_count),
              ("octal_digit_count",
               octal_digit_count),
              ("first_escape_pos",
               escws_count),
              ("max_line_len", max_line_len),
              ("mean_line_len",
               mean_line_len),
              ("hex_digit_count",
               term_count),
              ("digit_distribution",
               start_pos),
              ("other_body_chars",
               term_pos),
              ("body_chars", data_chars),
              ("binary_digit_count",
               binary_digit_count))
    return {"total": total, "header": header_bits,
            "preamble": header_bits,
            "payload": payload_bits,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": Counter(seq),
            "split": split,
            "chunks": 1,
            "chunk_size": line_size,
            "window": line_size,
            "per_chunk": per_entry,
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits": 8 * data_bytes,
            "packed_bytes": data_bytes,
            "metadata": {"bytes": len(text),
                         "pack": 1,
                         "unpack": 2,
                         "files": 1,
                         "name_bytes":
                             len(member_name)},
            "lit_bits": data_bits,
            "rep_bits": byte_pad,
            "exp_bits": 8 * pad_count,
            "uncomp_bits": 8 * dict_bytes,
            "files": 1,
            "extra_n": 0,
            "archive_blocks": 2,
            "fixed": header_bits,
            "covering_counts": Counter(seq),
            "covered_counts": Counter(),
            "distinct": distinct,
            "check": len(text),
            "check_hex": tuple(
                member_name.encode()),
            "data_bytes": data_bytes,
            "data_padded_bytes":
                data_bytes + pad_count,
            "total_bytes": total // 8
            if container_mode != "data_only"
            else data_bytes,
            "trailer": 0,
            "subtotal_bytes":
                data_bytes + pad_count,
            "archive_pad_bytes": pad_count,
            "archive_block": 2,
            "dict_bytes": dict_bytes,
            "header_vals": header_vals,
            "header_hex": header_hex,
            "trailer_vals": (num_lines,
                             data_chars,
                             pad_count,
                             data_chars),
            "trailer_hex": (
                tuple(footer_line),
                tuple(member_name.encode())),
            "magic": ("-----BEGIN",),
            "namesize": len(member_name),
            "mode": line_size,
            "header_name_padded": len(header_line),
            "trailer_padded": 0,
            "member_name": member_name,
            "end_magic": (0, len(member_name), 0),
            "fields": fields,
            "decode_ok": ok,
            "covered": len(decoded) if ok else 0,
            "consumed": total if ok else 0,
            "trailing": 0,
            "header_block": len(header_line),
            "main_block": len(header_line),
            "file_block": len(header_line),
            "archive_block_bytes":
                len(header_line) + len(footer_line),
            "dir_offset": len(header_line),
            "dir_length": num_lines,
            "offsets": (len(header_line),),
            "header_bytes": header_line,
            "binary_text": text,
            "escape_chars": litws_count,
            "binary_data": payload,
            "binary_encoded": encoded}


_DECIMAL_MODES = ("primary", "boundary", "check",
                 "minimal", "chrprint")
_DECIMAL_DIGIT_MODES = ("primary", "boundary",
                        "check", "minimal",
                        "chrprint", "dent")
_DECIMAL_BINARY_MODES = ("binesc",)
_DECIMAL_OCTAL_MODES = ("octalesc",)


def _decimal_escape(byte, mode):
    if mode == "minimal":
        return "\\d" + str(byte)
    if mode == "dent":
        return "&#%d;" % (0x100 + byte)
    if mode == "binesc":
        return "\\b" + format(byte, "08b")
    if mode == "hexesc":
        return "\\x%02X" % byte
    if mode == "octalesc":
        return "\\%03o" % byte
    if mode == "shellesc":
        return "$'\\u01%02X'" % byte
    if mode == "regexesc":
        return "\\x{%03X}" % (0x100 + byte)
    if mode == "jsesc":
        return "\\u{%03X}" % (0x100 + byte)
    if mode == "cssesc":
        return "\\%06X" % (0x100 + byte)
    if mode == "hent":
        return "&#x%03X;" % (0x100 + byte)
    if mode == "chrprint":
        if 0x20 <= byte <= 0x7E and byte != 92:
            return chr(byte)
        return "\\d%03d" % byte
    return "\\d%03d" % byte


def _decimal_body_raw(data, mode):
    return "".join(
        _decimal_escape(byte, mode)
        for byte in data).encode("ascii")


def _decimal_pattern(mode):
    if mode == "minimal":
        return re.compile(
            rb"\\d(0|[1-9][0-9]{0,2})")
    if mode == "dent":
        return re.compile(rb"&#([0-9]{3});")
    if mode == "binesc":
        return re.compile(rb"\\b([01]{8})")
    if mode == "hexesc":
        return re.compile(rb"\\x([0-9A-F]{2})")
    if mode == "octalesc":
        return re.compile(rb"\\([0-7]{3})")
    if mode == "shellesc":
        return re.compile(
            rb"\$'\\u01([0-9A-F]{2})'")
    if mode == "regexesc":
        return re.compile(
            rb"\\x\{([0-9A-F]{3})\}")
    if mode == "jsesc":
        return re.compile(
            rb"\\u\{([0-9A-F]{3})\}")
    if mode == "cssesc":
        return re.compile(
            rb"\\([0-9A-F]{6})")
    if mode == "hent":
        return re.compile(
            rb"&#x([0-9A-F]{3});")
    return re.compile(rb"\\d([0-9]{3})")


def _decimal_digits(m, mode):
    return m.group(1)


def _decimal_scan(raw, mode):
    decimal_mode = mode in _DECIMAL_DIGIT_MODES
    binary_mode = mode in _DECIMAL_BINARY_MODES
    octal_mode = mode in _DECIMAL_OCTAL_MODES
    if decimal_mode:
        dist = [0] * 10
    elif binary_mode:
        dist = [0] * 2
    elif octal_mode:
        dist = [0] * 8
    else:
        dist = [0] * 16
    ent = 0
    first = -1
    d_count = 0
    decimal_digit_count = 0
    backslash = 0
    binary_digit_count = 0
    x_count = 0
    octal_count = 0
    hex_count = 0
    pat = _decimal_pattern(mode)
    i = 0
    while i < len(raw):
        m = pat.match(raw, i)
        if m:
            if first < 0:
                first = i
            ent += 1
            token = m.group(0)
            digits = _decimal_digits(m, mode)
            d_count += token.count(100)
            backslash += token.count(92)
            x_count += token.count(120)
            if decimal_mode:
                decimal_digit_count += len(digits)
                for c in digits:
                    dist[c - 48] += 1
            elif binary_mode:
                binary_digit_count += len(digits)
                dist[0] += digits.count(48)
                dist[1] += digits.count(49)
            elif octal_mode:
                octal_count += len(digits)
                for c in digits:
                    dist[c - 48] += 1
            else:
                hex_count += len(digits)
                for c in digits:
                    dist[int(chr(c), 16)] += 1
            i = m.end()
        else:
            i += 1
    other = len(raw) - d_count \
        - decimal_digit_count - backslash \
        - binary_digit_count - x_count \
        - octal_count - hex_count
    total_digit_count = decimal_digit_count \
        + binary_digit_count + octal_count \
        + hex_count
    return (d_count, decimal_digit_count,
            backslash, binary_digit_count,
            x_count, octal_count,
            ent, first, hex_count, tuple(dist),
            other, total_digit_count)


def _decimal_encode_raw(data, mode, line_size, eol):
    raw = _decimal_body_raw(data, mode)
    (d_count, decimal_digit_count, backslash,
     binary_digit_count, x_count, octal_count,
     ent, first, hex_count, dist, other,
     total_digit_count) = \
        _decimal_scan(raw, mode)
    if mode == "boundary" and line_size:
        lines = []
        cur = b""
        for byte in data:
            tok = _decimal_escape(
                byte, mode).encode("ascii")
            if cur and len(cur) + len(tok) \
                    > line_size:
                lines.append(cur)
                cur = tok
            else:
                cur += tok
        if cur:
            lines.append(cur)
    elif line_size:
        lines = [raw[i:i + line_size]
                 for i in range(0, len(raw),
                                line_size)]
    else:
        lines = [raw] if raw else []
    pad_count = len(lines) - 1 if lines else 0
    body = eol.join(lines)
    encoded_chars = len(raw)
    phys = [len(r) for r in lines]
    stats = (d_count, decimal_digit_count,
             backslash, binary_digit_count,
             x_count, octal_count,
             ent, first, pad_count, encoded_chars,
             max(phys) if phys else 0,
             round(sum(phys) / len(phys), 12)
             if phys else 0.0,
             hex_count, dist, other,
             total_digit_count)
    return body, encoded_chars, stats, lines


def _decimal_encode(payload, alphabet_mode,
                   line_size, eol):
    data = payload
    if alphabet_mode == "check":
        digest = hashlib.sha256(
            hashlib.sha256(payload).digest()
            ).digest()
        data = payload + digest[:4]
    return _decimal_encode_raw(data, alphabet_mode,
                              line_size, eol)


def _decimal_decode_body(body, mode, line_size,
                        eol, line_lens):
    if not body:
        return b"" if not line_lens else None
    contents = []
    pos = 0
    for idx, ln in enumerate(line_lens):
        content = body[pos:pos + ln]
        if len(content) != ln:
            return None
        pos += ln
        contents.append(content)
        if eol:
            if body[pos:pos + len(eol)] != eol:
                return None
            pos += len(eol)
    if pos != len(body):
        return None
    for row in contents:
        if line_size and len(row) > line_size:
            return None
        if mode != "chrprint" and \
                row[-1:] in (b" ", b"\t"):
            return None
    text = b"".join(contents)
    if any(c >= 128 for c in text):
        return None
    out = bytearray()
    i = 0
    pat = _decimal_pattern(mode)
    while i < len(text):
        m = pat.match(text, i)
        if m:
            digits = _decimal_digits(m, mode)
            if mode in _DECIMAL_MODES:
                value = int(digits, 10)
            elif mode == "dent":
                value = int(digits, 10) - 0x100
            elif mode in _DECIMAL_BINARY_MODES:
                value = int(digits, 2)
            elif mode in ("regexesc", "jsesc",
                          "cssesc", "hent"):
                value = int(digits, 16) - 0x100
            elif mode in _DECIMAL_OCTAL_MODES:
                value = int(digits, 8)
            else:
                value = int(digits, 16)
            if value < 0 or value > 255:
                return None
            out.append(value)
            i = m.end()
        elif mode == "chrprint":
            c = text[i]
            if not (0x20 <= c <= 0x7E) or c == 92:
                return None
            out.append(c)
            i += 1
        else:
            return None
    back = bytes(out)
    again, _c, _s, _l = _decimal_encode_raw(
        back, mode, line_size, eol)
    expect = again + (eol if _l else b"")
    if expect != body:
        return None
    return back


def decimal_core(seq, line_size=64,
                alphabet_mode="primary",
                padding_mode="primary",
                line_mode="crlf",
                label_mode="primary",
                container_mode="primary",
                data_mode="wlit"):
    seq = list(seq)
    n = len(seq)
    distinct = _sorted_syms(set(seq))
    v = len(distinct)
    index = {x: i for i, x in enumerate(distinct)}
    wlit = max(1, ceil_log2(v)) if v else 0
    if label_mode == "lower":
        member_name = "identifiers"
    elif label_mode == "longer":
        member_name = "IDENTIFIERS DATA"
    else:
        member_name = "IDENTIFIERS"
    dict_bytes = 0
    if data_mode == "byte8":
        data_bits = 8 * n
        data_bytes = n
        payload = bytes(index[x] % 256 for x in seq)
        byte_pad = 0
    elif data_mode == "utf8":
        payload = "".join(
            str(x) + "\n" for x in seq).encode()
        data_bytes = len(payload)
        data_bits = 8 * data_bytes
        byte_pad = 0
    elif data_mode == "dictionary":
        dict_bytes = sum(
            len(str(x).encode()) + 1
            for x in distinct)
        data_bits = n * wlit
        sym_bytes = (data_bits + 7) // 8
        data_bytes = dict_bytes + sym_bytes
        dictionary = b"".join(
            str(x).encode() + b"\n"
            for x in distinct)
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            sym = (packed << (
                sym_bytes * 8 - data_bits)
                ).to_bytes(sym_bytes, "big") \
                if sym_bytes else b""
        else:
            sym = bytes(sym_bytes)
        payload = dictionary + sym
        byte_pad = sym_bytes * 8 - data_bits
    else:
        data_bits = n * wlit
        data_bytes = (data_bits + 7) // 8
        if wlit and n:
            packed = 0
            for x in seq:
                packed = (packed << wlit) | index[x]
            payload = (packed << (
                data_bytes * 8 - data_bits)
                ).to_bytes(data_bytes, "big") \
                if data_bytes else b""
        else:
            payload = bytes(data_bytes)
        byte_pad = data_bytes * 8 - data_bits
    eol = b"\r\n" if line_mode == "crlf" else b"\n"
    if container_mode == "crlfs_excluded":
        eol = b""
    if label_mode == "lower":
        header_text = (
            f"-----begin {member_name}-----")
        footer_text = (
            f"-----end {member_name}-----")
    else:
        header_text = (
            f"-----BEGIN {member_name}-----")
        footer_text = (
            f"-----END {member_name}-----")
    header_line = header_text.encode() + eol
    footer_line = footer_text.encode() + eol
    encoded, data_chars, stats, lines = \
        _decimal_encode(payload, alphabet_mode,
                   line_size, eol)
    (d_count, decimal_digit_count, lit_count,
     binary_digit_count, x_count,
     octal_digit_count,
     litws_count, escws_count, pad_count,
     _enc_chars, max_line_len, mean_line_len,
     term_count, start_pos, term_pos,
     total_digit_count) = stats
    num_lines = len(lines)
    no_frame = container_mode in (
        "no_header_footer",
        "header_footer_excluded")
    frame_head = b"" if no_frame else header_line
    frame_tail = b"" if no_frame else footer_line
    body = encoded + (eol if lines else b"")
    text = frame_head + body + frame_tail
    split = {
        "header": 0 if no_frame else
            8 * len(header_text),
        "header_crlf": 0 if no_frame else
            8 * len(eol),
        "d_chars": 8 * d_count,
        "decimal_digit_chars":
            8 * decimal_digit_count,
        "backslash_chars": 8 * lit_count,
        "binary_digit_chars":
            8 * binary_digit_count,
        "x_chars": 8 * x_count,
        "octal_digit_chars":
            8 * octal_digit_count,
        "hex_digit_chars": 8 * term_count,
        "other_body_chars": 8 * term_pos,
        "line_crlfs":
            8 * len(eol) * pad_count,
        "final_crlf": 8 * len(eol)
            if lines else 0,
        "footer": 0 if no_frame else
            8 * len(footer_text),
        "footer_crlf": 0 if no_frame else
            8 * len(eol)}
    total = sum(split.values())
    assert total == 8 * len(text), (total, text)
    if container_mode == "data_only":
        total = data_bits
        split = {k: 0 for k in split}
    payload_bits = data_bits
    header_bits = total - payload_bits
    ok = True
    decoded = []
    if container_mode == "data_only":
        decoded = list(seq) if data_mode != "byte8" \
            or v <= 256 else []
        ok = decoded == seq
    else:
        raw = text
        if not no_frame:
            if not raw.startswith(header_line):
                ok = False
            raw = raw[len(header_line):]
            if not raw.endswith(footer_line):
                ok = False
            raw = raw[:len(raw) - len(footer_line)] \
                if footer_line else raw
        encoded_back = raw
        if encoded_back != body:
            ok = False
        payload_back = _decimal_decode_body(
            encoded_back, alphabet_mode,
            line_size, eol,
            [len(r) for r in lines])
        if payload_back is None:
            ok = False
            payload_back = b""
        expect_len = data_bytes + (
            4 if alphabet_mode == "check" else 0)
        if len(payload_back) != expect_len:
            ok = False
        if alphabet_mode == "check":
            if len(payload_back) < 4:
                ok = False
                payload_back = b""
            else:
                body, chk = (payload_back[:-4],
                             payload_back[-4:])
                digest = hashlib.sha256(
                    hashlib.sha256(body).digest()
                    ).digest()
                if chk != digest[:4]:
                    ok = False
                payload_back = body
        if payload_back != payload:
            ok = False
        if len(payload_back) != data_bytes:
            ok = False
        fork = payload_back
        if data_mode == "byte8":
            decoded = [distinct[b] if b < v else None
                       for b in fork]
        elif data_mode == "utf8":
            decoded = fork.decode().splitlines() \
                if fork else []
        elif data_mode == "dictionary":
            sym = fork[dict_bytes:]
            if wlit and n:
                packed = int.from_bytes(sym, "big")
                total_sym_bits = len(sym) * 8
                decoded = []
                for t in range(n):
                    shift = total_sym_bits \
                        - wlit * (t + 1)
                    _sym = ((packed >> shift)
                        & ((1 << wlit) - 1))
                    decoded.append(
                        distinct[_sym]
                        if _sym < v else None)
            else:
                decoded = []
        else:
            if wlit and n:
                packed = int.from_bytes(fork, "big")
                decoded = []
                for t in range(n):
                    shift = data_bytes * 8 \
                        - wlit * (t + 1)
                    _sym = ((packed >> shift)
                        & ((1 << wlit) - 1))
                    decoded.append(
                        distinct[_sym]
                        if _sym < v else None)
            else:
                decoded = []
        ok = bool(ok and decoded == seq)
    elements = []
    element_bases = []
    cumulative = 0
    for t, x in enumerate(seq):
        charge = wlit if data_mode in (
            "wlit", "dictionary") else 8
        cumulative += charge
        elements.append(
            (t + 1, 0, "literal", t + 1, 1,
             (x, index[x]), charge, cumulative))
        element_bases.append(charge)
    allocated = [0.0] * n
    if n:
        for t, x in enumerate(seq):
            if data_mode == "utf8":
                allocated[t] = 8 * (
                    len(str(x).encode()) + 1) \
                    + header_bits / n
            else:
                allocated[t] = (wlit if data_mode in
                                ("wlit", "dictionary")
                                else 8) \
                    + header_bits / n
    counts = Counter()
    counts["entry"] = 1
    counts["literal"] = n
    per_entry = ((0, n, "decimal", data_mode, n,
                  8 * len(header_line),
                  8 * data_bytes, byte_pad,
                  data_bytes),)
    header_vals = (
        header_text, member_name, line_size,
        alphabet_mode, line_size, data_bytes,
        num_lines, len(header_line),
        data_chars, pad_count, byte_pad,
        len(text), data_chars, num_lines,
        litws_count, len(footer_line),
        len(footer_line), len(text), line_size,
        data_mode, len(header_line), byte_pad)
    header_hex = (
        tuple(member_name.encode()),
        tuple(b"-----BEGIN"),
        tuple(str(line_size).encode()),
        tuple(header_text.encode()),
        tuple(footer_text.encode()),
        tuple(b"-----END"))
    fields = (("header", len(header_line)),
              ("data_bytes", data_bytes),
              ("lines", num_lines),
              ("encoded_chars", data_chars),
              ("line_breaks",
               pad_count),
              ("escape_count",
               litws_count),
              ("text_bytes", len(text)),
              ("d_count", d_count),
              ("decimal_digit_count",
               decimal_digit_count),
              ("backslash_count", lit_count),
              ("binary_digit_count",
               binary_digit_count),
              ("x_count", x_count),
              ("octal_digit_count",
               octal_digit_count),
              ("first_escape_pos",
               escws_count),
              ("max_line_len", max_line_len),
              ("mean_line_len",
               mean_line_len),
              ("hex_digit_count",
               term_count),
              ("digit_distribution",
               start_pos),
              ("other_body_chars",
               term_pos),
              ("body_chars", data_chars),
              ("total_digit_count",
               total_digit_count))
    return {"total": total, "header": header_bits,
            "preamble": header_bits,
            "payload": payload_bits,
            "elements": elements,
            "element_bases": element_bases,
            "allocated": allocated,
            "lit_freq": Counter(seq),
            "split": split,
            "chunks": 1,
            "chunk_size": line_size,
            "window": line_size,
            "per_chunk": per_entry,
            "counts": counts,
            "ml_vals": [], "of_vals": [],
            "rep_slots": [],
            "wlit": wlit,
            "packed_bits": 8 * data_bytes,
            "packed_bytes": data_bytes,
            "metadata": {"bytes": len(text),
                         "pack": 1,
                         "unpack": 2,
                         "files": 1,
                         "name_bytes":
                             len(member_name)},
            "lit_bits": data_bits,
            "rep_bits": byte_pad,
            "exp_bits": 8 * pad_count,
            "uncomp_bits": 8 * dict_bytes,
            "files": 1,
            "extra_n": 0,
            "archive_blocks": 2,
            "fixed": header_bits,
            "covering_counts": Counter(seq),
            "covered_counts": Counter(),
            "distinct": distinct,
            "check": len(text),
            "check_hex": tuple(
                member_name.encode()),
            "data_bytes": data_bytes,
            "data_padded_bytes":
                data_bytes + pad_count,
            "total_bytes": total // 8
            if container_mode != "data_only"
            else data_bytes,
            "trailer": 0,
            "subtotal_bytes":
                data_bytes + pad_count,
            "archive_pad_bytes": pad_count,
            "archive_block": 2,
            "dict_bytes": dict_bytes,
            "header_vals": header_vals,
            "header_hex": header_hex,
            "trailer_vals": (num_lines,
                             data_chars,
                             pad_count,
                             data_chars),
            "trailer_hex": (
                tuple(footer_line),
                tuple(member_name.encode())),
            "magic": ("-----BEGIN",),
            "namesize": len(member_name),
            "mode": line_size,
            "header_name_padded": len(header_line),
            "trailer_padded": 0,
            "member_name": member_name,
            "end_magic": (0, len(member_name), 0),
            "fields": fields,
            "decode_ok": ok,
            "covered": len(decoded) if ok else 0,
            "consumed": total if ok else 0,
            "trailing": 0,
            "header_block": len(header_line),
            "main_block": len(header_line),
            "file_block": len(header_line),
            "archive_block_bytes":
                len(header_line) + len(footer_line),
            "dir_offset": len(header_line),
            "dir_length": num_lines,
            "offsets": (len(header_line),),
            "header_bytes": header_line,
            "decimal_text": text,
            "escape_chars": litws_count,
            "decimal_data": payload,
            "decimal_encoded": encoded}

def decimal_profile(ids):
    key = tuple(ids)
    if key in _PROFILE_CACHE:
        return _PROFILE_CACHE[key]
    result = _decimal_profile_uncached(list(ids))
    _PROFILE_CACHE[key] = result
    return result


def _decimal_profile_uncached(ids):
    freq = frequencies(ids)
    n, v = len(ids), len(freq)
    vk = vk_of(freq)
    freqs = list(freq.values())
    v1, v2 = vk.get(1, 0), vk.get(2, 0)
    h = plugin_from_freq(freq) if n else 0.0
    h_bits = h / math.log(2)
    ln_v = math.log(v) if v > 1 else 0.0
    even = ratio(h, ln_v)
    plugin = (r12(h), r12(h_bits),
              r12(h / math.log(10)),
              r12(math.exp(h)) if n else 0.0,
              r12(even),
              r12(1 - even) if ln_v > 0 else 0.0,
              r12(ln_v - h) if v else 0.0)
    core = decimal_core(ids)
    binary_total = float(binary_core(ids)["total"])
    hex_total = float(hex_core(ids)["total"])
    octal_total = float(octal_core(ids)["total"])
    shell_total = float(shell_core(ids)["total"])
    regex_total = float(regex_core(ids)["total"])
    js_total = float(js_core(ids)["total"])
    css_total = float(css_core(ids)["total"])
    hent_total = float(hent_core(ids)["total"])
    uesc_total = float(uesc_core(ids)["total"])
    utf7_total = float(utf7_core(ids)["total"])
    puny_total = float(puny_core(ids)["total"])
    pct_total = float(pct_core(ids)["total"])
    qp_total = float(qp_core(ids)["total"])
    base91_total = float(base91_core(ids)["total"])
    z85_total = float(z85_core(ids)["total"])
    base45_total = float(base45_core(ids)["total"])
    base62_total = float(base62_core(ids)["total"])
    base58_total = float(base58_core(ids)["total"])
    base85_total = float(base85_core(ids)["total"])
    base16_total = float(base16_core(ids)["total"])
    base32_total = float(base32_core(ids)["total"])
    base64_total = float(base64_core(ids)["total"])
    yenc_total = float(yenc_core(ids)["total"])
    xxe_total = float(xxe_core(ids)["total"])
    uue_total = float(uue_core(ids)["total"])
    hqx_total = float(hqx_core(ids)["total"])
    hog_total = float(hog_core(ids)["total"])
    grp_total = float(grp_core(ids)["total"])
    wad_total = float(wad_core(ids)["total"])
    pak_total = float(pak_core(ids)["total"])
    zoo_total = float(zoo_core(ids)["total"])
    arc_total = float(arc_core(ids)["total"])
    lha_total = float(lha_core(ids)["total"])
    arj_total = float(arj_core(ids)["total"])
    cab_total = float(cab_core(ids)["total"])
    rar_total = float(rar_core(ids)["total"])
    ar_total = float(ar_core(ids)["total"])
    cpio_total = float(cpio_core(ids)["total"])
    tar_total = float(tar_core(ids)["total"])
    sevenz_total = float(
        sevenz_core(ids)["total"])
    zip_total = float(zip_core(ids)["total"])
    zlib_total = float(
        zlib_core(ids)["total"])
    gzip_total = float(
        gzip_core(ids)["total"])
    xz_total = float(xz_core(ids)["total"])
    bzip2_total = float(
        bzip2_core(ids)["total"])
    lzx_total = float(
        lzx_core(ids)["total"])
    adaptive_total = float(
        adaptive_bits(ids, 0.5)[0]) if n \
        else 0.0
    lznt1_total = float(
        lznt1_core(ids)["total"])
    lzrw_total = float(
        lzrw_core(ids)["total"])
    lzjb_total = float(
        lzjb_core(ids)["total"])
    lzf_total = float(
        lzf_core(ids)["total"])
    lzma_total = float(
        lzma_core(ids)["total"])
    lzo_total = float(
        lzo_core(ids)["total"])
    snappy_total = float(
        snappy_core(ids)["total"])
    lz4_total = float(
        lz4_core(ids)["total"])
    zstd_total = float(
        zstd_core(ids)["total"])
    brotli_total = float(
        brotli_core(ids)["total"])
    deflate_total = float(
        deflate_core(ids)["total"])
    b_lz = float(core["total"])
    per_token = ratio(b_lz, n)
    occ_lengths = core["allocated"]
    elias_c = elias_core(ids)
    pm_c = pm_core(ids)
    gol = golomb_core(ids)
    rans_c = rans_core(ids)
    tans_c = tans_core(ids)
    lengths_h, _, _ = huffman_tree(freq)
    huff_total = float(sum(f * lengths_h[x]
                           for x, f in freq.items()))
    shannon_total = float(sum(
        f * (0 if f == n
             else math.ceil(-math.log2(f / n)))
        for f in freq.values())) if n else 0.0
    l_ideal = n * h_bits
    _, lz_total = lz_bits(ids)
    bwt = bwt_core(ids)
    ppm = ppm_core(ids)
    ctw = ctw_core(ids)
    rep = repair_metrics(ids)
    dmc = dmc_core(ids)
    lzss_total = float(lzss_core(ids)["total"])
    other_totals = [
        ("decimal", b_lz),
        ("binary", binary_total),
        ("hex", hex_total),
        ("octal", octal_total),
        ("shell", shell_total),
        ("regex", regex_total),
        ("js", js_total),
        ("css", css_total),
        ("hent", hent_total),
        ("uesc", uesc_total),
        ("utf7", utf7_total),
        ("puny", puny_total),
        ("pct", pct_total),
        ("qp", qp_total),
        ("base91", base91_total),
        ("z85", z85_total),
        ("base45", base45_total),
        ("base62", base62_total),
        ("base58", base58_total),
        ("base85", base85_total),
        ("base16", base16_total),
        ("base32", base32_total),
        ("base64", base64_total),
        ("yenc", yenc_total),
        ("xxe", xxe_total),
        ("uue", uue_total),
        ("hqx", hqx_total),
        ("hog", hog_total),
        ("grp", grp_total),
        ("wad", wad_total),
        ("pak", pak_total),
        ("zoo", zoo_total),
        ("arc", arc_total),
        ("lha", lha_total),
        ("arj", arj_total),
        ("cab", cab_total),
        ("rar", rar_total),
        ("ar", ar_total),
        ("cpio", cpio_total),
        ("tar", tar_total),
        ("7z", sevenz_total),
        ("zip", zip_total),
        ("zlib", zlib_total),
        ("gzip", gzip_total),
        ("xz", xz_total),
        ("bzip2", bzip2_total),
        ("lzx", lzx_total),
        ("lznt1", lznt1_total),
        ("lzrw", lzrw_total),
        ("lzjb", lzjb_total),
        ("lzf", lzf_total),
        ("lzma", lzma_total),
        ("lzo", lzo_total),
        ("snappy", snappy_total),
        ("lz4", lz4_total),
        ("zstd", zstd_total),
        ("brotli", brotli_total),
        ("deflate", deflate_total),
        ("lzss", lzss_total),
        ("lzw", float(lzw_core(ids)["total"])),
        ("lz77", lzss_total),
        ("adaptive_huffman",
         float(ah_total_fast(ids))),
        ("elias_delta",
         float(elias_c["totals"]["delta"])),
        ("elias_gamma",
         float(elias_c["totals"]["gamma"])),
        ("elias_omega",
         float(elias_c["totals"]["omega"])),
        ("package_merge", float(pm_c["total"])),
        ("golomb", float(gol["total"])),
        ("huffman", huff_total),
        ("shannon_length", shannon_total),
        ("fixed_length",
         float(n * ceil_log2(v)) if v > 1 else 0.0),
        ("byte_8n", float(8 * n)),
        ("arithmetic_ideal", l_ideal),
        ("arithmetic_terminated",
         l_ideal + 2 if n else 0.0),
        ("adaptive_arithmetic", adaptive_total),
        ("tans", tans_c["total_bits"]),
        ("rans", rans_c["total_bits"]),
        ("dmc", dmc["total_bits"]),
        ("repair", rep["b_fixed"]),
        ("ctw", ctw["total_bits"]),
        ("ppm", ppm["total_bits"]),
        ("bwt_mtf", bwt["b_mtf"]),
        ("lz78", lz_total)]
    comparisons = tuple(
        (label, r12(other), r12(b_lz - other),
         r12(ratio(b_lz, other)),
         r12(other - b_lz),
         r12(ratio(other, b_lz)))
        for label, other in other_totals)
    elems = core["elements"]
    counts = core["counts"]
    literal_n = counts.get("literal", 0)
    rep_n = 0
    explicit_n = 0
    token_n = literal_n
    lzma_chunk_n = core["archive_blocks"]
    uncomp_chunk_n = core["extra_n"]
    chunk_n = core["chunks"]

    def stats_row(vals):
        return (r12(mean_of(vals)),
                r12(median_of(vals)),
                min(vals) if vals else 0,
                max(vals) if vals else 0,
                r12(pop_std(vals)))

    def dist_rows(vals):
        cnts = Counter(vals)
        return tuple(
            (x, cnts[x],
             r12(ratio(cnts[x], len(vals))))
            for x in sorted(cnts))

    def class_rows(pairs):
        tot = sum(c for _lab, c in pairs)
        return tuple(
            (lab, c, r12(ratio(c, tot)))
            for lab, c in pairs)

    lit_freq = core["lit_freq"]
    lit_rows = [(x, lit_freq.get(x, 0))
                for x in core["distinct"]]
    lit_top = sorted(
        lit_rows,
        key=lambda r: (-r[1], repr(r[0])))[:10]
    lit_bottom = sorted(
        lit_rows,
        key=lambda r: (r[1], repr(r[0])))[:10]
    width_v = ceil_log2(v) if v > 1 else 0
    header = core["header"]
    payload = core["payload"]
    split = core["split"]
    split_rows = tuple(
        (label, bits, r12(ratio(bits, b_lz)))
        for label, bits in (
            ("header", split["header"]),
            ("header_crlf", split["header_crlf"]),
            ("d_chars",
             split["d_chars"]),
            ("decimal_digit_chars",
             split["decimal_digit_chars"]),
            ("backslash_chars",
             split["backslash_chars"]),
            ("binary_digit_chars",
             split["binary_digit_chars"]),
            ("x_chars",
             split["x_chars"]),
            ("octal_digit_chars",
             split["octal_digit_chars"]),
            ("hex_digit_chars",
             split["hex_digit_chars"]),
            ("other_body_chars",
             split["other_body_chars"]),
            ("line_crlfs",
             split["line_crlfs"]),
            ("final_crlf",
             split["final_crlf"]),
            ("footer", split["footer"]),
            ("footer_crlf", split["footer_crlf"]),
            ))
    savings = tuple(
        (label, r12(other), r12(other - b_lz),
         r12(ratio(other, b_lz)))
        for label, other in (
            ("fixed_length", float(n * width_v)),
            ("stored", float(8 + 8 * n)),
            ("byte_8n", float(8 * n))))
    ml_vals = core["ml_vals"]
    of_vals = core["of_vals"]
    charge_vals = [e[6] for e in elems]
    primary_tuple = (
        core["total"], r12(per_token),
        r12(ratio(payload, n)),
        r12(per_token - h_bits),
        r12(ratio(per_token, h_bits)),
        r12(ratio(h_bits, per_token)),
        r12(b_lz - l_ideal),
        header, payload,
        r12(ratio(header, b_lz)),
        r12(ratio(payload, b_lz)),
        token_n, literal_n, rep_n, explicit_n,
        chunk_n, lzma_chunk_n, uncomp_chunk_n, n,
        r12(ratio(token_n, n)),
        r12(ratio(n, n)),
        r12(ratio(rep_n + explicit_n, token_n)),
        stats_row(ml_vals),
        stats_row(of_vals),
        stats_row(charge_vals),
        dist_rows(ml_vals),
        dist_rows(of_vals),
        dist_rows(core["rep_slots"]),
        dist_rows([e[2] for e in elems]),
        split_rows,
        (core["wlit"], core["chunk_size"],
         core["window"]),
        (chunk_n, lzma_chunk_n, uncomp_chunk_n),
        (token_n, chunk_n, n),
        tuple(lit_top), tuple(lit_bottom),
        (core["decode_ok"], core["covered"],
         core["consumed"], core["trailing"]),
        savings,
        class_rows((
            ("ml_2", sum(1 for x in ml_vals
                         if x == 2)),
            ("ml_3", sum(1 for x in ml_vals
                         if x == 3)),
            ("ml_4_6", sum(1 for x in ml_vals
                           if 4 <= x <= 6)),
            ("ml_7_12", sum(1 for x in ml_vals
                            if 7 <= x <= 12)),
            ("ml_13_32", sum(1 for x in ml_vals
                             if 13 <= x <= 32)),
            ("ml_33_plus", sum(1 for x in ml_vals
                               if x >= 33)))),
        class_rows((
            ("of_1", sum(1 for x in of_vals
                         if x == 1)),
            ("of_2", sum(1 for x in of_vals
                         if x == 2)),
            ("of_3_4", sum(1 for x in of_vals
                           if 3 <= x <= 4)),
            ("of_5_8", sum(1 for x in of_vals
                           if 5 <= x <= 8)),
            ("of_9_32", sum(1 for x in of_vals
                            if 9 <= x <= 32)),
            ("of_33_plus", sum(1 for x in of_vals
                               if x >= 33)))),
        tuple(
            (lab, c, r12(ratio(c, tot)))
            for lab, c, tot in (
                ("entry", chunk_n, chunk_n),
                ("header_block", lzma_chunk_n,
                 chunk_n),
                ("extra_block",
                 uncomp_chunk_n, chunk_n),
                ("token", token_n, token_n),
                ("literal", literal_n, token_n),
                ("rep_match", rep_n, token_n),
                ("explicit_match", explicit_n,
                 token_n),
                ("match", rep_n + explicit_n,
                 token_n),
                ("covered", n, n))),
        (core["chunk_size"], core["window"],
         core["trailer"],
         core["header_name_padded"]),
        core["per_chunk"],
        (split["header"],
         header,
         core["exp_bits"],
         8 * core["namesize"],
         core["rep_bits"],
         core["archive_pad_bytes"],
         core["packed_bits"],
         core["packed_bytes"],
         header, r12(ratio(header, b_lz)),
         core["total_bytes"],
         core["chunks"], core["trailer"],
         core["files"],
         core["metadata"]["name_bytes"],
         core["lit_bits"], core["rep_bits"],
         core["exp_bits"], core["uncomp_bits"],
         core["check"],
         core["check_hex"], core["files"],
         core["fields"], core["data_bytes"],
         core["data_padded_bytes"],
         core["subtotal_bytes"],
         core["archive_pad_bytes"],
         core["archive_block"],
         core["dict_bytes"],
         core["header_vals"],
         core["header_hex"],
         core["trailer_vals"],
         core["trailer_hex"],
         core["magic"], core["namesize"],
         core["mode"],
         core["header_name_padded"],
         core["trailer_padded"],
         core["member_name"],
         core["end_magic"]))
    token_tuple = (list(elems[:10]),
                   list(elems[max(0, len(elems)
                                  - 10):]))
    ks = sorted({k for k in
                 (1, 2, 4, 8, 16, 32, 64, 128, 256)
                 if k <= n} | ({n} if n else set()))
    prefix_rows, prev = [], None
    for k in ks:
        pc = decimal_core(ids[:k])
        pay_k = pc["total"]
        elem_k = len(pc["elements"])
        vals = (float(pay_k), ratio(pay_k, k),
                ratio(pay_k, k))
        if prev is None:
            diffs_p = (0.0,) * 6
        else:
            diffs_p = (r12(vals[0] - prev[0]),
                       r12(ratio(vals[0], prev[0])),
                       r12(vals[1] - prev[1]),
                       r12(ratio(vals[1], prev[1])),
                       r12(vals[2] - prev[2]),
                       r12(ratio(vals[2], prev[2])))
        prefix_rows.append(
            (k, elem_k, pay_k,
             r12(vals[1]), r12(vals[2])) + diffs_p)
        prev = vals
    decimal_tuple = (primary_tuple, comparisons,
                token_tuple, tuple(prefix_rows))
    primary = per_token

    def variant_row(label, seq=None, **kw):
        if seq is None:
            seq = ids
        seq = list(seq)
        c = decimal_core(seq, **kw)
        bpt = ratio(c["total"], len(seq))
        return (label, c["total"], r12(bpt),
                c["header"], c["payload"],
                len(c["elements"]),
                c["counts"].get("rep_match", 0)
                + c["counts"].get(
                    "explicit_match", 0),
                c["counts"].get(
                    "uncompressed_chunk", 0),
                r12(bpt - per_token),
                r12(ratio(bpt, per_token)),
                c["decode_ok"])

    hapax = {x for x, f in freq.items() if f == 1}
    dis = {x for x, f in freq.items() if f < 2}

    def capped_seq(cap_k):
        seen = Counter()
        out = []
        for x in ids:
            seen[x] += 1
            out.append(x if seen[x] <= cap_k
                       else "__overflow__")
        return out

    variant_rows = [
        variant_row("line_76", line_size=76),
        variant_row("line_72", line_size=72),
        variant_row("no_wrapping",
                    line_size=0),
        variant_row("escape_boundary_60",
                    alphabet_mode="boundary",
                    line_size=60),
        variant_row("minimal_decimal",
                    alphabet_mode="minimal"),
        variant_row("decimal_entity",
                    alphabet_mode="dent"),
        variant_row("binary_escape",
                    alphabet_mode="binesc"),
        variant_row("hex_escape",
                    alphabet_mode="hexesc"),
        variant_row("octal_escape",
                    alphabet_mode="octalesc"),
        variant_row("shell_escape",
                    alphabet_mode="shellesc"),
        variant_row("regex_escape",
                    alphabet_mode="regexesc"),
        variant_row("js_escape",
                    alphabet_mode="jsesc"),
        variant_row("css_escape",
                    alphabet_mode="cssesc"),
        variant_row("html_entity",
                    alphabet_mode="hent"),
        variant_row("chr_printable",
                    alphabet_mode="chrprint"),
        variant_row("checksum_double_sha256",
                    alphabet_mode="check"),
        variant_row("lf", line_mode="lf"),
        variant_row("longer_label",
                    label_mode="longer"),
        variant_row("no_header_footer",
                    container_mode=
                    "no_header_footer"),
        variant_row("header_footer_excluded",
                    container_mode=
                    "header_footer_excluded"),
        variant_row("crlfs_excluded",
                    container_mode="crlfs_excluded"),
        variant_row("container_excluded",
                    container_mode="data_only"),
        variant_row("data_8bit",
                    data_mode="byte8"),
        variant_row("data_utf8_newline",
                    data_mode="utf8"),
        variant_row("data_dictionary",
                    data_mode="dictionary"),
        variant_row("reversed",
                    list(reversed(ids))),
        variant_row("hapax_merged",
                    ["__hapax__" if x in hapax else x
                     for x in ids]),
        variant_row("hapax_removed",
                    [x for x in ids
                     if x not in hapax]),
        variant_row("dis_merged",
                    ["__dis__" if x in dis else x
                     for x in ids])]
    for cap_k in (2, 3, 5):
        variant_rows.append(variant_row(
            f"cap_{cap_k}_overflow",
            capped_seq(cap_k)))
    half = n // 2
    nv_rows = [
        variant_row("first_half", ids[:half]),
        variant_row("second_half", ids[half:]),
        variant_row("even_positions", ids[1::2]),
        variant_row("odd_positions", ids[0::2])]
    if hapax:
        drop_type = _sorted_syms(hapax)[0]
        drop_ids = [x for x in ids if x != drop_type]
    else:
        drop_ids = list(ids)
    dup_ids = []
    for x in ids:
        dup_ids.append(x)
        if x in hapax:
            dup_ids.append(x)
    sensitivity = [
        variant_row("drop_one_hapax_type", drop_ids),
        variant_row("duplicate_hapax", dup_ids)]
    variants = (tuple(variant_rows), tuple(nv_rows),
                tuple(sensitivity))
    sgt = sgt_raw(freq) if n else {"h": 0.0, "p0": 0.0}
    sgt_full = (sgt["h"] - sgt["p0"]
                * math.log(sgt["p0"] / v1)
                if sgt["p0"] > 0 and v1 > 0
                else sgt["h"])
    sb_h = sb_primary(freq)[0]
    katz_h = katz_primary(freq)[0]
    jm_h = entropy_of(jm_qs(freqs))
    kn_h, mkn_h, _ = kn_primary(freq)
    wb_h, wb_full_h, _ = wb_primary(freq)
    ent_raw, rich_raw, sd_b = comparators_raw(ids)
    huff_l = ratio(huff_total, n)
    shannon_l = ratio(shannon_total, n)
    fixed_l = float(ceil_log2(v)) if v > 1 else 0.0
    adaptive_pt = (adaptive_bits(ids, 0.5)[0] / n
                   if n else 0.0)
    lz_pt = ratio(lz_total, n)
    lz_c = len(lz78_parse(ids)["phrases"])
    lz_norm = lz_c * math.log2(n) / n if n > 1 else 0.0
    ln2 = math.log(2)
    ppm_pt = ratio(ppm["total_bits"], n)
    ppm_esc = ratio(
        sum(ppm["escape_counts"].values()), n)
    ent_raw = [("decimal",
                ratio(b_lz, n) * ln2),
               ("binary",
                ratio(binary_total, n) * ln2),
               ("hex",
                ratio(hex_total, n) * ln2),
               ("octal",
                ratio(octal_total, n) * ln2),
               ("shell",
                ratio(shell_total, n) * ln2),
               ("regex",
                ratio(regex_total, n) * ln2),
               ("js",
                ratio(js_total, n) * ln2),
               ("css",
                ratio(css_total, n) * ln2),
               ("hent",
                ratio(hent_total, n) * ln2),
               ("uesc",
                ratio(uesc_total, n) * ln2),
               ("utf7",
                ratio(utf7_total, n) * ln2),
               ("puny",
                ratio(puny_total, n) * ln2),
               ("pct",
                ratio(pct_total, n) * ln2),
               ("qp",
                ratio(qp_total, n) * ln2),
               ("base91",
                ratio(base91_total, n) * ln2),
               ("z85",
                ratio(z85_total, n) * ln2),
               ("base45",
                ratio(base45_total, n) * ln2),
               ("base62",
                ratio(base62_total, n) * ln2),
               ("base58",
                ratio(base58_total, n) * ln2),
               ("base85",
                ratio(base85_total, n) * ln2),
               ("base16",
                ratio(base16_total, n) * ln2),
               ("base32",
                ratio(base32_total, n) * ln2),
               ("base64",
                ratio(base64_total, n) * ln2),
               ("yenc",
                ratio(yenc_total, n) * ln2),
               ("xxe",
                ratio(xxe_total, n) * ln2),
               ("uue",
                ratio(uue_total, n) * ln2),
               ("hqx",
                ratio(hqx_total, n) * ln2),
               ("hog",
                ratio(hog_total, n) * ln2),
               ("grp",
                ratio(grp_total, n) * ln2),
               ("wad",
                ratio(wad_total, n) * ln2),
               ("pak",
                ratio(pak_total, n) * ln2),
               ("zoo",
                ratio(zoo_total, n) * ln2),
               ("arc",
                ratio(arc_total, n) * ln2),
               ("lha",
                ratio(lha_total, n) * ln2),
               ("arj",
                ratio(arj_total, n) * ln2),
               ("cab",
                ratio(cab_total, n) * ln2),
               ("rar",
                ratio(rar_total, n) * ln2),
               ("ar",
                ratio(ar_total, n) * ln2),
               ("cpio",
                ratio(cpio_total, n) * ln2),
               ("tar",
                ratio(tar_total, n) * ln2),
               ("7z",
                ratio(sevenz_total, n) * ln2),
               ("zip",
                ratio(zip_total, n) * ln2),
               ("zlib",
                ratio(zlib_total, n) * ln2),
               ("gzip",
                ratio(gzip_total, n) * ln2),
               ("xz",
                ratio(xz_total, n) * ln2),
               ("bzip2",
                ratio(bzip2_total, n) * ln2),
               ("lzx",
                ratio(lzx_total, n) * ln2),
               ("lznt1",
                ratio(lznt1_total, n) * ln2),
               ("lzrw",
                ratio(lzrw_total, n)
                * ln2),
               ("lzjb",
                ratio(lzjb_total, n)
                * ln2),
               ("lzf",
                ratio(lzf_total, n)
                * ln2),
               ("lzma",
                ratio(lzma_total, n)
                * ln2),
               ("lzo",
                ratio(lzo_total, n)
                * ln2),
               ("snappy",
                ratio(snappy_total, n)
                * ln2),
               ("lz4",
                ratio(lz4_total, n)
                * ln2),
               ("zstd",
                ratio(zstd_total, n)
                * ln2),
               ("brotli",
                ratio(brotli_total, n)
                * ln2),
               ("deflate",
                ratio(deflate_total, n)
                * ln2),
               ("lzss",
                ratio(lzss_total, n) * ln2),
               ("lzw",
                ratio(lzw_core(ids)["total"], n)
                * ln2),
               ("lz77", ratio(lzss_total, n) * ln2),
               ("adaptive_huffman",
                ratio(ah_total_fast(ids), n)
                * ln2),
               ("elias_delta", ratio(
                elias_c["totals"]["delta"], n) * ln2),
               ("elias_gamma", ratio(
                elias_c["totals"]["gamma"], n) * ln2),
               ("elias_omega", ratio(
                elias_c["totals"]["omega"], n) * ln2),
               ("package_merge", ratio(
                pm_c["total"], n) * ln2),
               ("package_merge_l", 10.0 if n else 0.0),
               ("golomb", ratio(
                gol["total"], n) * ln2),
               ("golomb_m", float(gol["m"])
                if n else 0.0),
               ("tans", ratio(
                tans_c["total_bits"], n) * ln2),
               ("tans_e", float(tans_c["e"])
                if n else 0.0),
               ("rans", ratio(
                rans_c["total_bits"], n) * ln2),
               ("rans_e", float(rans_c["e"])
                if n else 0.0),
               ("dmc", ratio(dmc["total_bits"], n)
                * ln2),
               ("dmc_states",
                float(len(dmc["states"])) if n else 0.0),
               ("repair", rep["per_token"] * ln2),
               ("repair_g_over_n", rep["g_over_n"]),
               ("ctw", ratio(ctw["total_bits"], n)
                * ln2),
               ("ppm", ppm_pt * ln2),
               ("ppm_escapes_per_token", ppm_esc),
               ("bwt_mtf", bwt["per_token"] * ln2),
               ("bwt_run_count_share",
                ratio(bwt["run_count"], bwt["m"])),
               ("lz78", lz_pt * ln2),
               ("lz78_normalized_complexity", lz_norm),
               ("huffman", huff_l * ln2),
               ("shannon_length", shannon_l * ln2),
               ("fixed_length", fixed_l * ln2),
               ("arithmetic_ideal", h_bits * ln2),
               ("arithmetic_terminated",
                ratio(l_ideal + 2, n) * ln2 if n else 0.0),
               ("adaptive_arithmetic_alpha_0p5",
                adaptive_pt * ln2),
               ("simple_good_turing", sgt["h"]),
               ("simple_good_turing_full", sgt_full),
               ("stupid_backoff", sb_h),
               ("katz_backoff", katz_h),
               ("jelinek_mercer", jm_h),
               ("kneser_ney", kn_h),
               ("modified_kneser_ney", mkn_h),
               ("witten_bell", wb_h),
               ("witten_bell_full", wb_full_h),
               ("perks",
                dirichlet_at(freqs, ratio(1, v))[0]),
               ("laplace",
                dirichlet_at(freqs, 1.0)[0]),
               ("jeffreys",
                dirichlet_at(freqs, 0.5)[0]),
               ("wolpert_wolf",
                dirichlet_at(
                    freqs,
                    1 / math.sqrt(n) if n else 0.0)[0]),
               ("nsb", nsb_raw(freqs)["primary"])] \
        + ent_raw
    raw_labels = {"package_merge_l", "golomb_m",
                  "tans_e", "rans_e",
                  "simpson", "gini_simpson",
                  "berger_parker",
                  "lz78_normalized_complexity",
                  "bwt_run_count_share",
                  "ppm_escapes_per_token",
                  "repair_g_over_n", "dmc_states"}
    sd_bits = sd_b / ln2
    entropy_comp = []
    for label, val in ent_raw:
        val_b = val if label in raw_labels else val / ln2
        entropy_comp.append(
            (label, r12(val_b),
             r12(val_b - h_bits),
             r12(ratio(val_b, h_bits)),
             r12(val_b - per_token),
             r12(ratio(val_b, per_token)),
             r12(ratio(val_b - h_bits, sd_bits)),
             r12(ratio(val_b - per_token, sd_bits))))
    exp_h = math.exp(h) if n else 0.0
    two_lz = 2.0 ** min(per_token, 1000.0) \
        if n else 0.0
    richness_comp = [
        (label, r12(val), r12(val - exp_h),
         r12(ratio(val, exp_h)), r12(val - two_lz),
         r12(ratio(val, two_lz)))
        for label, val in rich_raw]
    shares = (r12(ratio(v1, v)), r12(ratio(v2, v)),
              r12(ratio(v - v1, v)), r12(ratio(v1, n)),
              r12(ratio(2 * v2, n)))
    first_pos = {}
    for _i, _x in enumerate(ids, 1):
        first_pos.setdefault(_x, _i)
    spectrum = []
    cum_type = cum_token = cum_ent = cum_lz = 0.0
    for k in range(1, 11):
        group = [x for x in freq if freq[x] == k]
        count = len(group)
        cum_type += ratio(count, v)
        cum_token += ratio(k * count, n)
        group_ent = (count * (k / n)
                     * (-math.log(k / n)) / h
                     if n and h > 0 else 0.0)
        cum_ent += group_ent
        idx = [i for i, x in enumerate(ids)
               if freq[x] == k]
        lz_share = ratio(
            sum(occ_lengths[i] for i in idx), b_lz)
        cum_lz += lz_share
        spectrum.append(
            (k, count, r12(ratio(count, v)),
             r12(ratio(k * count, n)), r12(cum_type),
             r12(cum_token), r12(group_ent),
             r12(cum_ent), r12(lz_share),
             r12(cum_lz),
             r12(mean_of([occ_lengths[i]
                          for i in idx])),
             r12(mean_of([first_pos[x]
                          for x in group]))))
    gt = [x for x in freq if freq[x] > 10]
    gt_ent = sum((freq[x] / n)
                 * (-math.log(freq[x] / n)) / h
                 for x in gt) if n and h > 0 else 0.0
    gt_idx = [i for i, x in enumerate(ids)
              if freq[x] > 10]
    gt_lz = ratio(sum(occ_lengths[i] for i in gt_idx),
                  b_lz)
    spectrum.append(
        ("gt10", len(gt), r12(ratio(len(gt), v)),
         r12(ratio(sum(freq[x] for x in gt), n)),
         r12(ratio(v, v)), r12(ratio(n, n)),
         r12(gt_ent), r12(cum_ent + gt_ent),
         r12(gt_lz), r12(cum_lz + gt_lz),
         r12(mean_of([occ_lengths[i]
                      for i in gt_idx])),
         r12(mean_of([first_pos[x]
                      for x in gt]))))
    core_vals = (h_bits, per_token)
    eligible_ids = _sorted_syms(
        x for x, f in freq.items() if f >= 3)
    per_id = []
    raw_tpt, raw_opt = {}, {}
    for ident in eligible_ids:
        f = freq[ident]
        p = ratio(f, n)
        self_info = -math.log2(p) if p > 0 else 0.0
        term = -p * math.log(p) if p > 0 else 0.0
        occ_ids = list(ids)
        occ_ids.remove(ident)
        type_ids = [x for x in ids if x != ident]

        def leave(seq):
            seq_freq = frequencies(seq)
            hb = (plugin_from_freq(seq_freq)
                  / math.log(2) if seq else 0.0)
            vals = (hb,
                    ratio(decimal_core(seq)["total"],
                          len(seq)))
            out = [r12(x) for x in vals]
            for val, base in zip(vals, core_vals):
                out.append(r12(val - base))
                out.append(r12(ratio(val, base)))
            return tuple(out), vals

        occ, occ_vals = leave(occ_ids)
        typ, typ_vals = leave(type_ids)
        raw_tpt[ident] = typ_vals[1] - core_vals[1]
        raw_opt[ident] = occ_vals[1] - core_vals[1]
        alloc_bits = sum(
            occ_lengths[i]
            for i, x in enumerate(ids)
            if x == ident)
        per_id.append(
            (ident, f, r12(p), r12(self_info),
             r12(term), r12(ratio(term, h)),
             core["covering_counts"].get(ident, 0),
             core["covered_counts"].get(ident, 0),
             r12(alloc_bits),
             r12(ratio(alloc_bits, b_lz)))
            + occ + typ)
    if eligible_ids:
        band_defs = [lambda d: d < -0.1,
                     lambda d: -0.1 <= d < -0.01,
                     lambda d: -0.01 <= d < 0,
                     lambda d: 0 <= d < 0.01,
                     lambda d: 0.01 <= d < 0.1,
                     lambda d: d >= 0.1]
        bands_e = [_sorted_syms(
            x for x in eligible_ids
            if test(raw_tpt[x]))
            for test in band_defs]
        elig_desc = sorted(eligible_ids,
                           key=lambda x: (-freq[x],
                                          repr(x)))
        elig_asc = sorted(eligible_ids,
                          key=lambda x: (freq[x],
                                         repr(x)))

        def entry(x):
            p = ratio(freq[x], n)
            return (x, freq[x],
                    r12(-math.log2(p)) if p > 0 else 0.0,
                    r12(sum(
                        occ_lengths[i]
                        for i, y in
                        enumerate(ids)
                        if y == x)),
                    r12(raw_tpt[x]),
                    r12(raw_opt[x]))

        eligible = (len(eligible_ids),
                    stats4([raw_tpt[x]
                            for x in eligible_ids]),
                    stats4([raw_opt[x]
                            for x in eligible_ids]),
                    [(len(bd), bd) for bd in bands_e],
                    [entry(x) for x in elig_desc[:10]],
                    [entry(x) for x in elig_asc[:10]],
                    per_id)
    else:
        eligible = (0, (0.0,) * 4, (0.0,) * 4,
                    [(0, [])] * 6, [], [], [])
    if n and v:
        vals = list(freq.values())
        summary = [r12(v / n), r12(n / v),
                   r12(median_of(vals)),
                   r12(pop_std(vals))]
        bands = {
            "above_mean": _sorted_syms(
                x for x, f in freq.items()
                if f * v > n),
            "at_mean": _sorted_syms(
                x for x, f in freq.items()
                if f * v == n),
            "below_mean": _sorted_syms(
                x for x, f in freq.items()
                if f * v < n)}
    else:
        summary = [0.0, 0.0, 0.0, 0.0]
        bands = {"above_mean": [], "at_mean": [],
                 "below_mean": []}
    return {"plugin": plugin,
            "decimal": decimal_tuple,
            "primary": r12(primary),
            "variants": variants,
            "entropy_comp": entropy_comp,
            "richness_comp": richness_comp,
            "shares": shares, "spectrum": spectrum,
            "eligible": eligible, "summary": summary,
            "bands": bands}



def top_shares(ids):
    freq = frequencies(ids)
    n = len(ids)
    if not n:
        return [0.0, 0.0, 0.0]
    desc = sorted(freq.values(), reverse=True)
    return [r12(sum(desc[:min(k, len(desc))]) / n)
            for k in (1, 5, 10)]

def doc_texts():
    return [p.read_text(errors="replace")
            for p in sorted(REPO.rglob("*.md"))]


def doc_anchors():
    out = []
    for text in doc_texts():
        out += re.findall(
            r"config_check identifier-decimal-escape",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(
        r"identifier-decimal-escape", t,
        flags=re.IGNORECASE)) for t in doc_texts())


def test_config_check_identifier_decimal_escape_total():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_config_check_identifier_decimal_escape_maximum():
    ids = identifier_stream()
    assert max(frequencies(ids).values()) == \
        EXPECTED_MAX_FREQUENCY
    assert at_frequency(ids, EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED


def test_config_check_identifier_decimal_escape_minimum():
    ids = identifier_stream()
    assert min(frequencies(ids).values()) == \
        EXPECTED_MIN_FREQUENCY
    assert at_frequency(ids, EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED


def test_config_check_identifier_decimal_escape_plugin():
    profile = decimal_profile(identifier_stream())
    assert profile["plugin"] == EXPECTED_PLUGIN
    h = EXPECTED_PLUGIN[0]
    assert abs(EXPECTED_PLUGIN[1]
               - h / math.log(2)) < 1e-9
    assert abs(EXPECTED_PLUGIN[3]
               - math.exp(h)) < 1e-9


def test_config_check_identifier_decimal_escape_primary():
    profile = decimal_profile(identifier_stream())
    assert profile["decimal"] == EXPECTED_DECIMAL
    assert profile["primary"] == EXPECTED_PRIMARY
    prim = EXPECTED_DECIMAL[0]
    assert abs(prim[1] - EXPECTED_PRIMARY) < 1e-9
    assert abs(prim[1] - prim[0] / EXPECTED_TOTAL) \
        < 1e-9
    assert prim[7] + prim[8] == prim[0]
    assert abs(prim[9] + prim[10] - 1.0) < 1e-9
    assert abs(prim[3] - (prim[1]
               - EXPECTED_PLUGIN[1])) < 1e-9
    assert prim[12] + prim[13] + prim[14] == prim[11]
    assert prim[15] == 1 and prim[17] == 0
    assert prim[18] == EXPECTED_TOTAL
    assert sum(r[1] for r in prim[25]) == \
        prim[13] + prim[14]
    assert sum(r[1] for r in prim[26]) == \
        prim[13] + prim[14]
    assert sum(r[1] for r in prim[27]) == prim[13]
    assert sum(r[1] for r in prim[29]) == prim[0]
    assert [r[0] for r in prim[29]] == [
        "header",
        "header_crlf",
        "d_chars",
        "decimal_digit_chars",
        "backslash_chars",
        "binary_digit_chars",
        "x_chars",
        "octal_digit_chars",
        "hex_digit_chars",
        "other_body_chars",
        "line_crlfs",
        "final_crlf",
        "footer",
        "footer_crlf",
        ]
    assert prim[29][0][1] == 216
    assert prim[29][1][1] == 16
    assert prim[29][2][1] == \
        8 * prim[42][22][7][1]
    assert prim[29][3][1] == \
        8 * prim[42][22][8][1]
    assert prim[29][4][1] == \
        8 * prim[42][22][9][1]
    assert prim[29][5][1] == 0
    assert prim[29][6][1] == 0
    assert prim[29][7][1] == 0
    assert prim[29][8][1] == 0
    assert prim[29][9][1] == 0
    assert prim[29][10][1] == \
        16 * prim[42][22][4][1]
    assert prim[29][11][1] == 16
    assert prim[29][12][1] == 200
    assert prim[29][13][1] == 16
    assert prim[42][22][3][1] == \
        5 * prim[42][23]
    assert prim[42][22][19][1] == \
        prim[42][22][3][1]
    assert prim[42][22][5][1] == prim[42][23]
    assert prim[42][22][7][1] == prim[42][23]
    assert prim[42][22][8][1] == \
        3 * prim[42][23]
    assert prim[42][22][9][1] == prim[42][23]
    assert prim[42][22][10][1] == 0
    assert prim[42][22][11][1] == 0
    assert prim[42][22][12][1] == 0
    assert prim[42][22][16][1] == 0
    assert sum(prim[42][22][17][1]) == \
        3 * prim[42][23]
    assert len(prim[42][22][17][1]) == 10
    assert prim[42][22][20] == \
        ("total_digit_count",
         3 * prim[42][23])
    assert prim[0] % 8 == 0
    assert sum(r[1] for r in prim[29]) == prim[0]
    assert prim[31] == (prim[15], prim[16],
                        prim[17])
    assert prim[32] == (prim[11], prim[15],
                        EXPECTED_TOTAL)
    assert prim[35] == (True, EXPECTED_TOTAL,
                        prim[0], 0)
    assert sum(r[1] for r in prim[37]) == \
        prim[13] + prim[14]
    assert sum(r[1] for r in prim[38]) == \
        prim[13] + prim[14]
    assert prim[39][0][1] == prim[15]
    assert prim[39][3][1] == prim[11]
    assert prim[39][4][1] == prim[12]
    assert prim[39][5][1] == prim[13]
    assert prim[39][6][1] == prim[14]
    assert prim[40] == (64, 64, 0,
                        prim[42][36])
    assert sum(r[1] for r in prim[41]) == \
        EXPECTED_TOTAL
    assert sum(r[4] for r in prim[41]) == prim[11]
    assert sum(r[5] for r in prim[41]) == \
        8 * prim[40][3]
    assert prim[42][0] == prim[29][0][1]
    assert prim[42][1] == prim[7]
    assert prim[42][2] == 8 * prim[42][5]
    assert prim[42][3] == 88
    assert prim[42][6] == 8 * prim[42][23]
    assert prim[42][7] == prim[42][23]
    assert prim[42][8] == prim[7]
    assert prim[42][10] * 8 == prim[0]
    assert prim[42][11] == 1
    assert prim[42][12] == 0
    assert prim[42][14] == 11
    assert prim[42][15] == prim[8]
    assert prim[42][19] == prim[42][10]
    assert prim[42][20] == tuple(
        b"IDENTIFIERS")
    assert prim[42][21] == 1
    assert prim[42][22][0][0] == "header"
    assert prim[42][22][1][0] == "data_bytes"
    assert prim[42][22][1][1] == prim[42][23]
    assert prim[42][22][2][0] == "lines"
    assert prim[42][22][3][0] == \
        "encoded_chars"
    assert prim[42][22][4][0] == \
        "line_breaks"
    assert prim[42][22][4][1] == prim[42][5]
    assert prim[42][29][12] == prim[42][22][3][1]
    assert prim[42][22][5][0] == \
        "escape_count"
    assert prim[42][22][5][1] == \
        prim[42][29][14]
    assert prim[42][22][6] == (
        "text_bytes", prim[42][10])
    assert prim[42][24] == prim[42][23] \
        + prim[42][5]
    assert prim[42][25] == prim[42][24]
    assert prim[42][26] == prim[42][5]
    assert prim[42][27] == 2
    assert prim[42][28] == 0
    assert prim[42][29][0] == (
        "-----BEGIN IDENTIFIERS-----")
    assert prim[42][29][1] == "IDENTIFIERS"
    assert prim[42][29][2] == 64
    assert prim[42][29][3] == "primary"
    assert prim[42][29][4] == 64
    assert prim[42][29][5] == prim[42][23]
    assert prim[42][29][8] == prim[42][29][12]
    assert prim[42][29][11] == prim[42][10]
    assert prim[42][29][18] == 64
    assert prim[42][30][0] == tuple(
        b"IDENTIFIERS")
    assert prim[42][30][1] == tuple(b"-----BEGIN")
    assert prim[42][30][2] == tuple(b"64")
    assert prim[42][30][5] == tuple(b"-----END")
    assert prim[42][31][0] == prim[42][29][6]
    assert prim[42][31][1] == prim[42][29][8]
    assert prim[42][31][2] == prim[42][5]
    assert prim[42][31][3] == \
        prim[42][29][12]
    assert prim[42][33] == ("-----BEGIN",)
    assert prim[42][34] == 11
    assert prim[42][35] == 64
    assert prim[42][36] == prim[42][29][7]
    assert prim[42][37] == 0
    assert prim[42][38] == "IDENTIFIERS"
    assert prim[42][39] == (0, 11, 0)
    assert len(EXPECTED_DECIMAL[1]) == 82
    assert EXPECTED_DECIMAL[1][0][0] == "decimal"
    assert EXPECTED_DECIMAL[1][1][0] == "binary"
    assert EXPECTED_DECIMAL[1][2][0] == "hex"
    assert EXPECTED_DECIMAL[1][3][0] == "octal"
    assert EXPECTED_DECIMAL[1][4][0] == "shell"
    assert EXPECTED_DECIMAL[1][5][0] == "regex"
    assert EXPECTED_DECIMAL[1][6][0] == "js"
    assert EXPECTED_DECIMAL[1][7][0] == "css"
    assert EXPECTED_DECIMAL[1][8][0] == "hent"
    assert EXPECTED_DECIMAL[1][9][0] == "uesc"
    assert EXPECTED_DECIMAL[1][10][0] == "utf7"
    assert EXPECTED_DECIMAL[1][11][0] == "puny"
    assert EXPECTED_DECIMAL[1][12][0] == "pct"
    assert EXPECTED_DECIMAL[1][13][0] == "qp"
    assert EXPECTED_DECIMAL[1][14][0] == "base91"
    assert EXPECTED_DECIMAL[1][15][0] == "z85"
    assert EXPECTED_DECIMAL[1][16][0] == "base45"
    assert EXPECTED_DECIMAL[1][17][0] == "base62"
    assert EXPECTED_DECIMAL[1][18][0] == "base58"
    assert EXPECTED_DECIMAL[1][19][0] == "base85"
    assert EXPECTED_DECIMAL[1][20][0] == "base16"
    assert EXPECTED_DECIMAL[1][21][0] == "base32"
    assert EXPECTED_DECIMAL[1][22][0] == "base64"
    assert EXPECTED_DECIMAL[1][23][0] == "yenc"
    assert EXPECTED_DECIMAL[1][24][0] == "xxe"
    assert EXPECTED_DECIMAL[1][25][0] == "uue"
    assert EXPECTED_DECIMAL[1][26][0] == "hqx"
    assert EXPECTED_DECIMAL[1][27][0] == "hog"
    assert EXPECTED_DECIMAL[1][28][0] == "grp"
    assert EXPECTED_DECIMAL[1][29][0] == "wad"
    assert EXPECTED_DECIMAL[1][30][0] == "pak"
    assert EXPECTED_DECIMAL[1][31][0] == "zoo"
    assert EXPECTED_DECIMAL[1][32][0] == "arc"
    assert EXPECTED_DECIMAL[1][33][0] == "lha"
    assert EXPECTED_DECIMAL[1][34][0] == "arj"
    assert EXPECTED_DECIMAL[1][35][0] == "cab"
    assert EXPECTED_DECIMAL[1][36][0] == "rar"
    assert EXPECTED_DECIMAL[1][37][0] == "ar"
    assert EXPECTED_DECIMAL[1][38][0] == "cpio"
    assert EXPECTED_DECIMAL[1][39][0] == "tar"
    assert EXPECTED_DECIMAL[1][40][0] == "7z"
    assert EXPECTED_DECIMAL[1][41][0] == "zip"
    assert EXPECTED_DECIMAL[1][42][0] == "zlib"
    assert EXPECTED_DECIMAL[1][43][0] == "gzip"
    assert prim[42][22][7][0] == "d_count"
    assert prim[42][22][8][0] == \
        "decimal_digit_count"
    assert prim[42][22][9][0] == \
        "backslash_count"
    assert prim[42][22][10][0] == \
        "binary_digit_count"
    assert prim[42][22][11][0] == "x_count"
    assert prim[42][22][12][0] == \
        "octal_digit_count"
    assert prim[42][22][13][0] == \
        "first_escape_pos"
    assert prim[42][22][13][1] == 0
    assert prim[42][22][16][0] == \
        "hex_digit_count"
    assert prim[42][22][17][0] == \
        "digit_distribution"
    assert sum(prim[42][22][17][1]) == \
        prim[42][22][20][1]
    assert prim[42][22][18][0] == \
        "other_body_chars"
    assert prim[42][22][18][1] == 0
    assert prim[42][22][19] == \
        ("body_chars", 5 * prim[42][23])
    assert prim[42][22][14][0] == \
        "max_line_len"
    assert prim[42][22][15][0] == \
        "mean_line_len"
    assert 0 < prim[42][22][14][1] <= 64
    assert 0 < prim[42][22][15][1] <= \
        prim[42][22][14][1]
    assert prim[42][22][4][1] == \
        prim[42][22][2][1] - 1
    assert EXPECTED_DECIMAL[1][44][0] == "xz"
    for row in EXPECTED_DECIMAL[1]:
        assert abs(row[2] - (prim[0] - row[1])) < 1e-9
        assert abs(row[4] - (row[1] - prim[0])) < 1e-9
    token = EXPECTED_DECIMAL[2]
    assert len(token[0]) == min(10, prim[11]
                                + prim[17])
    assert len(token[1]) == min(10, prim[11]
                                + prim[17])
    for elem in token[0] + token[1]:
        assert elem[2] in ("literal", "rep_match",
                           "explicit_match",
                           "uncompressed")
        assert elem[6] > 0
        if elem[2] == "literal":
            assert elem[4] == 1
        elif elem[2] in ("rep_match",
                         "explicit_match"):
            assert elem[4] >= 2
            assert elem[5] >= 1


def test_config_check_identifier_decimal_escape_prefix():
    rows = EXPECTED_DECIMAL[3]
    prim = EXPECTED_DECIMAL[0]
    assert rows[-1][0] == EXPECTED_TOTAL
    assert rows[-1][2] == prim[0]
    for row in rows:
        assert abs(row[3] - row[2] / row[0]) < 1e-9
        assert abs(row[4] - row[2] / row[0]) < 1e-9


def test_config_check_identifier_decimal_escape_variants():
    profile = decimal_profile(identifier_stream())
    assert profile["variants"] == EXPECTED_VARIANTS
    rows = EXPECTED_VARIANTS[0]
    assert len(rows) == 32
    for row in rows:
        assert row[3] + row[4] == row[1]
        assert row[5] >= row[7]
        assert abs(row[8] - (row[2]
                   - EXPECTED_PRIMARY)) < 1e-9
        assert row[10] is True or (
            row[0] == "data_8bit"
            and EXPECTED_DISTINCT > 256), row[0]


def test_config_check_identifier_decimal_escape_nv_sens():
    nv = EXPECTED_VARIANTS[1]
    assert [r[0] for r in nv] == [
        "first_half", "second_half",
        "even_positions", "odd_positions"]
    for row in nv:
        assert row[3] + row[4] == row[1]
        assert row[10] is True
        assert abs(row[8] - (row[2]
                   - EXPECTED_PRIMARY)) < 1e-9
    sens = EXPECTED_VARIANTS[2]
    assert len(sens) == 2
    for row in sens:
        assert row[10] is True
        assert abs(row[8] - (row[2]
                   - EXPECTED_PRIMARY)) < 1e-9


def test_config_check_identifier_decimal_escape_comp():
    profile = decimal_profile(identifier_stream())
    assert profile["entropy_comp"] == \
        EXPECTED_ENTROPY_COMP
    assert len(EXPECTED_ENTROPY_COMP) == 115
    assert [r[0] for r in EXPECTED_ENTROPY_COMP[:6]] \
        == ["decimal", "binary", "hex", "octal",
            "shell", "regex"]
    for row in EXPECTED_ENTROPY_COMP:
        assert abs(row[2] - (row[1]
                   - EXPECTED_PLUGIN[1])) < 1e-9
        assert abs(row[4] - (row[1]
                   - EXPECTED_PRIMARY)) < 1e-9
    assert profile["richness_comp"] == \
        EXPECTED_RICHNESS_COMP
    assert len(EXPECTED_RICHNESS_COMP) == 14
    assert profile["shares"] == EXPECTED_SHARES
    assert abs(EXPECTED_RICHNESS_COMP[-1][1]
               - EXPECTED_DISTINCT
               / EXPECTED_TOTAL) < 1e-9


def test_config_check_identifier_decimal_escape_spectrum():
    profile = decimal_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM
    assert [r[0] for r in EXPECTED_SPECTRUM] == \
        list(range(1, 11)) + ["gt10"]
    assert sum(r[1] for r in EXPECTED_SPECTRUM) == \
        EXPECTED_DISTINCT
    assert EXPECTED_SPECTRUM[-1][4] == 1.0
    assert EXPECTED_SPECTRUM[-1][5] == 1.0
    assert EXPECTED_SPECTRUM[-1][9] == 1.0


def test_config_check_identifier_decimal_escape_eligible():
    profile = decimal_profile(identifier_stream())
    assert profile["eligible"] == EXPECTED_ELIGIBLE


def test_config_check_identifier_decimal_escape_elig_ids():
    band_ids = []
    for count, band in EXPECTED_ELIGIBLE[3]:
        assert count == len(band)
        assert band == sorted(band)
        band_ids += band
    assert len(EXPECTED_ELIGIBLE[3]) == 6
    assert len(band_ids) == EXPECTED_ELIGIBLE[0]
    assert len(set(band_ids)) == len(band_ids)
    per_id = EXPECTED_ELIGIBLE[6]
    assert [e[0] for e in per_id] == sorted(band_ids)
    assert all(e[1] >= 3 for e in per_id)
    for entry in per_id:
        assert len(entry) == 22
        assert abs(entry[2] - entry[1]
                   / EXPECTED_TOTAL) < 1e-9
        assert abs(entry[3]
                   + math.log2(entry[2])) < 1e-9
        assert entry[6] >= 1
        assert entry[7] <= entry[1]
        assert entry[8] >= 0.0
        assert 0.0 <= entry[9] <= 1.0
        # occ leave at 10, type at 16; B/N
        # at +1, its delta at +4 in each.
        assert abs(entry[14] - (entry[11]
                   - EXPECTED_PRIMARY)) < 1e-9
        assert abs(entry[20] - (entry[17]
                   - EXPECTED_PRIMARY)) < 1e-9


def test_config_check_identifier_decimal_escape_elig_order():
    top_f = [e[1] for e in EXPECTED_ELIGIBLE[4]]
    bottom_f = [e[1] for e in EXPECTED_ELIGIBLE[5]]
    assert top_f == sorted(top_f, reverse=True)
    assert bottom_f == sorted(bottom_f)
    for stats in EXPECTED_ELIGIBLE[1:3]:
        assert stats[2] <= stats[1] <= stats[3]
        assert stats[2] <= stats[0] <= stats[3]


def test_config_check_identifier_decimal_escape_summary():
    profile = decimal_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert abs(EXPECTED_SUMMARY[0]
               - EXPECTED_DISTINCT / EXPECTED_TOTAL) < 1e-9
    assert abs(EXPECTED_SUMMARY[1]
               - EXPECTED_TOTAL / EXPECTED_DISTINCT) < 1e-9


def test_config_check_identifier_decimal_escape_bands():
    profile = decimal_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v)
              for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_config_check_identifier_decimal_escape_top_shares():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_config_check_identifier_decimal_escape_top10():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    assert [(i + 1, ident, f) for i, (ident, f)
            in enumerate(ranked[:10])] == EXPECTED_TOP10


def test_config_check_identifier_decimal_escape_bottom10():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    assert [(i + 1, ident, f) for i, (ident, f)
            in enumerate(ranked[:10])] == EXPECTED_BOTTOM10


def test_config_check_identifier_decimal_escape_dist():
    freq = frequencies(identifier_stream())
    dist = dict(sorted(Counter(freq.values()).items()))
    assert dist == EXPECTED_FOF
    assert sum(dist.values()) == EXPECTED_DISTINCT
    assert sum(f * c for f, c in dist.items()) == \
        EXPECTED_TOTAL


def test_config_check_identifier_decimal_escape_probes():
    gamma = 0.5772156649015328606
    assert abs(digamma(1) + gamma) < 1e-9
    assert abs(trigamma(1)
               - math.pi ** 2 / 6) < 1e-9
    assert gamma_codeword(5) == "00101"
    assert delta_codeword(5) == "01101"
    assert omega_codeword(4) == "101000"
    assert _bzip2_run_symbols(1) == [0]
    assert _bzip2_run_symbols(2) == [1]
    assert _bzip2_run_symbols(3) == [0, 0]
    assert _bzip2_run_symbols(4) == [1, 0]
    assert _xz_varint_bits(0) == 8
    assert _decimal_encode(
        b"", "primary", 64, b"\r\n") == \
        (b"", 0,
         (0, 0, 0, 0, 0, 0, 0, -1, 0, 0,
          0, 0.0, 0,
          (0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
          0, 0), [])
    assert _decimal_encode(
        b"\x00", "primary", 64,
        b"\r\n")[0] == b"\\d000"
    assert _decimal_encode(
        b"Hello", "primary", 64,
        b"\r\n")[0] == \
        b"\\d072\\d101\\d108" \
        b"\\d108\\d111"
    assert _decimal_encode(
        b"\x00\xff", "primary", 64,
        b"\r\n")[0] == \
        b"\\d000\\d255"
    assert _decimal_encode(
        b"\x00\x01\x0a\xff", "minimal", 64,
        b"\r\n")[0] == b"\\d0\\d1\\d10\\d255"
    assert _decimal_encode(
        b"\x00\xff", "dent", 64,
        b"\r\n")[0] == \
        b"&#256;&#511;"
    assert _decimal_encode(
        b"\xab\x00", "binesc", 64,
        b"\r\n")[0] == \
        b"\\b10101011\\b00000000"
    assert _decimal_encode(
        b"\x00\xff", "hexesc", 64,
        b"\r\n")[0] == b"\\x00\\xFF"
    assert _decimal_encode(
        b"\x00\xff", "octalesc", 64,
        b"\r\n")[0] == b"\\000\\377"
    assert _decimal_encode(
        b"\x00\xff", "shellesc", 64,
        b"\r\n")[0] == b"$'\\u0100'$'\\u01FF'"
    assert _decimal_encode(
        b"\x00\xff", "regexesc", 64,
        b"\r\n")[0] == b"\\x{100}\\x{1FF}"
    assert _decimal_encode(
        b"\x00\xff", "jsesc", 64,
        b"\r\n")[0] == b"\\u{100}\\u{1FF}"
    assert _decimal_encode(
        b"\x00\xff", "cssesc", 64,
        b"\r\n")[0] == b"\\000100\\0001FF"
    assert _decimal_encode(
        b"\x00\xff", "hent", 64,
        b"\r\n")[0] == b"&#x100;&#x1FF;"
    assert _decimal_encode(
        b"Hi&<>$'\\\x00", "chrprint", 64,
        b"\r\n")[0] == \
        b"Hi&<>$'\\d092\\d000"
    assert _decimal_decode_body(
        b"\\d000\r\n", "primary", 64,
        b"\r\n", [5]) == b"\x00"
    assert _decimal_decode_body(
        b"\\d072\\d101\r\n",
        "primary", 64, b"\r\n",
        [10]) == b"He"
    assert _decimal_decode_body(
        b"\\d256\r\n", "primary", 64,
        b"\r\n", [5]) is None
    assert _decimal_decode_body(
        b"\\d999\r\n", "primary", 64,
        b"\r\n", [5]) is None
    assert _decimal_decode_body(
        b"\\x000\r\n", "primary", 64,
        b"\r\n", [5]) is None
    assert _decimal_decode_body(
        b"d000\r\n", "primary", 64,
        b"\r\n", [4]) is None
    assert _decimal_decode_body(
        b"\\d00\r\n", "primary", 64,
        b"\r\n", [4]) is None
    assert _decimal_decode_body(
        b"\\d0\\d1\\d10\\d255\r\n",
        "minimal", 64, b"\r\n",
        [15]) == b"\x00\x01\x0a\xff"
    assert _decimal_decode_body(
        b"\\d00\r\n", "minimal", 64,
        b"\r\n", [4]) is None
    assert _decimal_decode_body(
        b"&#256;&#511;\r\n",
        "dent", 64, b"\r\n",
        [12]) == b"\x00\xff"
    assert _decimal_decode_body(
        b"&#255;\r\n", "dent", 64,
        b"\r\n", [6]) is None
    assert _decimal_decode_body(
        b"\\b10101011\\b00000000\r\n",
        "binesc", 64, b"\r\n",
        [20]) == b"\xab\x00"
    assert _decimal_decode_body(
        b"\\x00\\xFF\r\n", "hexesc", 64,
        b"\r\n", [8]) == b"\x00\xff"
    assert _decimal_decode_body(
        b"\\000\\377\r\n", "octalesc", 64,
        b"\r\n", [8]) == b"\x00\xff"
    assert _decimal_decode_body(
        b"$'\\u0100'$'\\u01FF'\r\n",
        "shellesc", 64, b"\r\n",
        [18]) == b"\x00\xff"
    assert _decimal_decode_body(
        b"\\x{100}\\x{1FF}\r\n", "regexesc",
        64, b"\r\n", [14]) == b"\x00\xff"
    assert _decimal_decode_body(
        b"\\u{100}\\u{1FF}\r\n", "jsesc",
        64, b"\r\n", [14]) == b"\x00\xff"
    assert _decimal_decode_body(
        b"\\000100\\0001FF\r\n", "cssesc",
        64, b"\r\n", [14]) == b"\x00\xff"
    assert _decimal_decode_body(
        b"&#x100;&#x1FF;\r\n", "hent", 64,
        b"\r\n", [14]) == b"\x00\xff"
    assert _decimal_decode_body(
        b"Hi&<>$'\\d092\\d000\r\n",
        "chrprint", 64, b"\r\n",
        [17]) == b"Hi&<>$'\\\x00"
    assert _decimal_decode_body(
        b"\\d000 \r\n", "primary", 64,
        b"\r\n", [6]) is None
    assert _decimal_decode_body(
        b"\\d000\t\r\n", "primary", 64,
        b"\r\n", [6]) is None
    assert _decimal_decode_body(
        b"\xff\\d000\r\n", "primary", 64,
        b"\r\n", [6]) is None
    check_enc = _decimal_encode(
        b"foob", "check", 64, b"\r\n")
    raw_back = _decimal_decode_body(
        check_enc[0] + b"\r\n", "check", 64,
        b"\r\n",
        [len(r) for r in check_enc[3]])
    assert raw_back[:4] == b"foob"
    assert len(raw_back) == 8
    single = decimal_core(["a", "a", "a", "a", "a"])
    assert single["decode_ok"] is True
    assert single["chunks"] == 1
    assert single["total"] == \
        sum(single["split"].values())
    assert single["header"] + single["payload"] \
        == single["total"]
    assert single["header_vals"][1] == \
        "IDENTIFIERS"
    assert single["header_vals"][2] == 64
    assert single["header_bytes"] == (
        b"-----BEGIN IDENTIFIERS-----\r\n")
    assert single["decimal_text"].startswith(
        b"-----BEGIN IDENTIFIERS-----\r\n")
    assert single["decimal_text"].endswith(
        b"-----END IDENTIFIERS-----\r\n")
    assert single["fields"][7] == \
        ("d_count", single["data_bytes"])
    assert single["fields"][8] == \
        ("decimal_digit_count",
         3 * single["data_bytes"])
    assert single["fields"][9] == \
        ("backslash_count",
         single["data_bytes"])
    assert single["fields"][10] == \
        ("binary_digit_count", 0)
    assert single["fields"][11] == \
        ("x_count", 0)
    assert single["fields"][12] == \
        ("octal_digit_count", 0)
    assert single["fields"][16] == \
        ("hex_digit_count", 0)
    assert single["fields"][20] == \
        ("total_digit_count",
         3 * single["data_bytes"])
    assert single["fields"][5][1] == \
        single["data_bytes"]
    assert single["fields"][13][1] == 0
    assert single["fields"][14][1] <= 64
    pair = decimal_core(["a", "b", "a", "b", "a", "b"])
    assert pair["decode_ok"] is True
    assert pair["wlit"] == 1
    seq = ["_a"] * 20 + ["B"] * 5 + ["c", "d", "e"]
    core = decimal_core(seq)
    assert core["decode_ok"] is True
    assert core["covered"] == len(seq)
    assert core["trailing"] == 0
    assert core["header"] + core["payload"] \
        == core["total"]
    long_lit = decimal_core(
        [f"x{i}" for i in range(70)])
    assert long_lit["chunks"] == 1
    assert long_lit["decode_ok"] is True
    for kw in ({"line_size": 76},
               {"line_size": 72},
               {"line_size": 0},
               {"alphabet_mode": "boundary",
                "line_size": 60},
               {"alphabet_mode": "minimal"},
               {"alphabet_mode": "dent"},
               {"alphabet_mode": "binesc"},
               {"alphabet_mode": "hexesc"},
               {"alphabet_mode": "octalesc"},
               {"alphabet_mode": "shellesc"},
               {"alphabet_mode": "regexesc"},
               {"alphabet_mode": "jsesc"},
               {"alphabet_mode": "cssesc"},
               {"alphabet_mode": "hent"},
               {"alphabet_mode": "chrprint"},
               {"alphabet_mode": "check"},
               {"line_mode": "lf"},
               {"label_mode": "longer"},
               {"container_mode":
                "no_header_footer"},
               {"container_mode":
                "header_footer_excluded"},
               {"container_mode":
                "crlfs_excluded"},
               {"container_mode": "data_only"},
               {"data_mode": "byte8"},
               {"data_mode": "utf8"},
               {"data_mode": "dictionary"}):
        assert decimal_core(seq, **kw)[
            "decode_ok"] is True, kw
    assert binary_core(seq)["decode_ok"] is True

    assert shell_core(seq)["decode_ok"] is True
    assert regex_core(seq)["decode_ok"] is True

    assert js_core(seq)["decode_ok"] is True
    assert css_core(seq)["decode_ok"] is True
    assert hent_core(seq)["decode_ok"] is True
    assert puny_core(seq)["decode_ok"] is True
    assert pct_core(seq)["decode_ok"] is True
    assert base91_core(seq)["decode_ok"] is True
    assert z85_core(seq)["decode_ok"] is True
    assert base45_core(seq)["decode_ok"] is True
    assert base45_core(seq)["decode_ok"] is True
    assert base62_core(seq)["decode_ok"] is True
    assert wad_core(seq)["decode_ok"] is True
    assert pak_core(seq)["decode_ok"] is True
    assert arc_core(seq)["decode_ok"] is True
    assert arj_core(seq)["decode_ok"] is True
    assert cab_core(seq)["decode_ok"] is True
    assert rar_core(seq)["decode_ok"] is True
    assert ar_core(seq)["decode_ok"] is True
    assert cpio_core(seq)["decode_ok"] is True
    assert sevenz_core(seq)["decode_ok"] is True
    assert zip_core(seq)["decode_ok"] is True
    assert zlib_core(seq)["decode_ok"] is True
    assert gzip_core(seq)["decode_ok"] is True
    assert xz_core(seq)["decode_ok"] is True
    assert bzip2_core(seq)["decode_ok"] is True
    assert lzx_core(seq)["decode_ok"] is True
    assert lznt1_core(seq)["decode_ok"] is True
    assert lzjb_core(seq)["decode_ok"] is True
    assert lzf_core(seq)["decode_ok"] is True
    assert lzma_core(seq)["decode_ok"] is True
    assert lzo_core(seq)["decode_ok"] is True
    assert snappy_core(seq)["decode_ok"] is True
    assert lz4_core(seq)["decode_ok"] is True
    assert zstd_core(seq)["decode_ok"] is True
    assert brotli_core(seq)["decode_ok"] is True
    assert deflate_core(seq)["decode_ok"] is True
    assert lzss_core(seq)["decode_ok"] is True
    assert ah_core(seq)["decode_ok"] is True
    assert ah_total_fast(seq) == \
        ah_core(seq)["total"]
    empty = decimal_profile([])
    assert empty["primary"] == 0.0
    assert empty["eligible"][0] == 0
    assert empty["summary"] == [0.0, 0.0, 0.0, 0.0]
    assert empty["decimal"][3] == ()
    repeated = decimal_profile(["a"] * 20)
    assert repeated["eligible"][0] == 1
    assert repeated["plugin"][0] == 0.0
    assert repeated["primary"] > 0.0
    mixed_seq = ["a", "b", "a", "c", "a", "b"]
    mixed = decimal_profile(mixed_seq)
    assert mixed["primary"] > 0.0
    h_bits = -(0.5 * math.log2(0.5)
               + (1 / 3) * math.log2(1 / 3)
               + (1 / 6) * math.log2(1 / 6))
    assert abs(mixed["plugin"][1] - h_bits) < 1e-9
    # Comparator cores still round-trip.
    assert pm_core(seq)["decode_ok"] is True
    assert golomb_core(seq)["decode_ok"] is True
    assert tans_core(seq)["decode_ok"] is True
    assert rans_core(seq)["decode_ok"] is True
    assert elias_core(seq)["decode_ok"] is True
    assert lzw_core(seq)["decode_ok"] is True


def test_config_check_identifier_decimal_escape_first_last():
    ids = identifier_stream()
    assert ids[:10] == EXPECTED_FIRST10
    assert ids[-10:] == EXPECTED_LAST10
    digest = hashlib.sha256(
        repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
