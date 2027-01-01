"""Static parity contract (#5894): scripts/closure_report.py
identifier-good-toulmin unseen-richness extrapolation
profile vs documented identifier-good-toulmin anchors.

Identifiers: ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr, ast.keyword.arg non-None; every
occurrence ordered by (lineno, col_offset) of owning
node, collection order tie-break; distinct
case-sensitively exactly as written. N total, V
distinct, f_i frequency, p_i=f_i/N, V_k=#{f_i=k},
mu=N/V (0.0 if V==0), median type-7 Q(0.5),
population std.

Good-Toulmin: term_k(t)=(-1)^(k+1)*t^k*V_k,
U_K(t)=sum_{k=1..K} term_k(t), S_K(t)=V+U_K(t), for
t in 0.25/0.5/1/2/4 and K=1..10. Grid rows in t,K
order: (t,K,U,S,U/S,V/S,log S or 0.0 if S<=0,
cancellation sum_{k<=K}|term_k|, |U|/cancellation).
Primary is S_10(1.0). Pairwise-t rows at K=10:
(t_a,t_b,S_a-S_b,S_a/S_b,U_a-U_b,U_a/U_b).
Successive-K rows per t, K=2..10: (t,K,
S_K-S_{K-1},S_K/S_{K-1},U_K-U_{K-1},U_K/U_{K-1}).
Damped rows d=0.5/0.75/0.9: (d,U=sum term_k(1)*
d^(k-1) k=1..10,S=V+U,S-primary,S/primary).
Sensitivity rows V_1+1,max(V_1-1,0),V_2+1,
max(V_2-1,0),V_3+1,max(V_3-1,0) (only that V_k
changed, V unchanged): (label,U_new,S_new,
U_new-U_10(1),U_new/U_10(1),S_new-primary,
S_new/primary). Raw signed values pinned even if
negative; floats 12dp; ratio 0.0 on zero/non-
positive denominator unless stated.

Comparators in order: Chao1 classic
V+V_1^2/(2V_2) if V_2>0 else V+V_1(V_1-1)/2; Chao1
bias-corrected V+V_1(V_1-1)/(2(V_2+1)); Zelterman
lambda=2V_2/V_1, S=V/(1-exp(-lambda)) fallback V;
Chao-Bunge S_cb(10): theta=1-V_1*Q_rare/n_rare^2,
n_rare=sum_{k<=10} kV_k, Q_rare=sum k^2 V_k,
S=#{f>10}+#{2<=f<=10}/theta fallback V if
theta<=0; Chao-Lee: C=1-V_1/N, gamma2=max(V/C*
sum f(f-1)/(N(N-1))-1,0), S=V/C+V_1/C*gamma2
fallback V if C<=0; Efron-Thisted S_10(1.0);
Chao-Shen effective exp(H_cs), H_cs=-sum p_hat
ln p_hat/(1-(1-p_hat)^N), p_hat=C f_i/N;
jackknife-1 V+V_1(N-1)/N; jackknife-2
V+V_1(2N-3)/N-V_2(N-2)^2/(N(N-1)) (0.0 if N<2);
bootstrap V+sum(1-p_i)^N; Good-Turing V/C fallback
V if C<=0; Margalef (V-1)/ln N; Menhinick
V/sqrt(N); TTR V/N. Comparator pairwise:
(label,value-primary,value/primary). Shares:
V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N.

Spectrum k=1..10 plus gt10: (k,V_k,type share,
token share,cumulative type,cumulative token,
signed term_k(1),cumulative U_k(1)); gt10
aggregates f_i>10, term=sum_{k>10}(-1)^(k+1)V_k,
cumulative U then full alternating sum, cumulative
shares full totals.

Eligible f_i>=3 (sorted): ident,f_i,p_i,leave-one-
occurrence-out primary (one occurrence removed;
N,V,spectrum rebuilt),delta,ratio,leave-one-type-
out primary (identifier excluded; rebuilt),delta,
ratio. Aggregates: count, mean/median/min/max of
leave-one-type delta, leave-one-type ratio,
leave-one-occurrence delta; bands by leave-one-
type delta (-inf,-1),[-1,-0.1),[-0.1,0),[0,0.1),
[0.1,1),[1,inf) counts+sorted lists; top/bottom-10
eligible by f_i desc/asc ident asc, with f_i,
leave-one-type delta, leave-one-occurrence delta.

Also TTR/mu/median/pop-std summary, mean bands
(f_i>mu,f_i==mu,f_i<mu counts+sorted lists),
top-1/5/10 shares, top/bottom-10,
frequency-of-frequencies, first/last, SHA-256 of
ordered stream, documented
``identifier-good-toulmin`` anchors in repo
Markdown (exact; none invented). Stdlib only;
target parsed as text, never imported/executed.
"""
import ast
import hashlib
import math
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REPO = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "closure_report.py"

EXPECTED_TOTAL = 345
EXPECTED_DISTINCT = 102
EXPECTED_MAX_FREQUENCY = 26
EXPECTED_MAX_SORTED = ['path']
EXPECTED_MIN_FREQUENCY = 1
EXPECTED_MIN_SORTED = ['ArgumentParser',
 'DictReader',
 'OSError',
 '__doc__',
 '__file__',
 '__name__',
 'abspath',
 'action',
 'append',
 'argparse',
 'ceil',
 'description',
 'dirname',
 'encoding',
 'exc',
 'exit',
 'floor',
 'format',
 'get',
 'group',
 'hashlib',
 'help',
 'hexdigest',
 'items',
 'iter',
 'join',
 'md5',
 'nargs',
 'newline',
 'parse_args',
 're',
 'read',
 'search',
 'strip',
 'update']
EXPECTED_GRID = [(0.25,
  1,
  8.75,
  110.75,
  0.079006772009,
  0.920993227991,
  4.707275408925,
  8.75,
  1.0),
 (0.25,
  2,
  7.3125,
  109.3125,
  0.066895368782,
  0.933104631218,
  4.694210752779,
  10.1875,
  0.717791411043),
 (0.25,
  3,
  7.546875,
  109.546875,
  0.068891741549,
  0.931108258451,
  4.696352539847,
  10.421875,
  0.724137931034),
 (0.25,
  4,
  7.51953125,
  109.51953125,
  0.068659271677,
  0.931340728323,
  4.696102900931,
  10.44921875,
  0.719626168224),
 (0.25,
  5,
  7.525390625,
  109.525390625,
  0.068709096421,
  0.931290903579,
  4.696156400231,
  10.455078125,
  0.719783299085),
 (0.25,
  6,
  7.524658203125,
  109.524658203125,
  0.06870286862,
  0.93129713138,
  4.696149712975,
  10.455810546875,
  0.719662829523),
 (0.25,
  7,
  7.524963378906,
  109.524963378906,
  0.068705463547,
  0.931294536453,
  4.696152499337,
  10.456115722656,
  0.71967101154),
 (0.25,
  8,
  7.524932861328,
  109.524932861328,
  0.068705204055,
  0.931294795945,
  4.696152220701,
  10.456146240234,
  0.719665992464),
 (0.25,
  9,
  7.524932861328,
  109.524932861328,
  0.068705204055,
  0.931294795945,
  4.696152220701,
  10.456146240234,
  0.719665992464),
 (0.25,
  10,
  7.524931907654,
  109.524931907654,
  0.068705195946,
  0.931294804054,
  4.696152211994,
  10.456147193909,
  0.719665835618),
 (0.5,
  1,
  17.5,
  119.5,
  0.146443514644,
  0.853556485356,
  4.783316371372,
  17.5,
  1.0),
 (0.5,
  2,
  11.75,
  113.75,
  0.103296703297,
  0.896703296703,
  4.734003057831,
  23.25,
  0.505376344086),
 (0.5,
  3,
  13.625,
  115.625,
  0.117837837838,
  0.882162162162,
  4.750352195833,
  25.125,
  0.542288557214),
 (0.5,
  4,
  13.1875,
  115.1875,
  0.11448724905,
  0.88551275095,
  4.74656123543,
  25.5625,
  0.515892420538),
 (0.5,
  5,
  13.375,
  115.375,
  0.115926327194,
  0.884073672806,
  4.748187692823,
  25.75,
  0.519417475728),
 (0.5,
  6,
  13.328125,
  115.328125,
  0.115566996342,
  0.884433003658,
  4.74778132641,
  25.796875,
  0.516656571775),
 (0.5,
  7,
  13.3671875,
  115.3671875,
  0.115866458996,
  0.884133541004,
  4.748119976554,
  25.8359375,
  0.517387360145),
 (0.5,
  8,
  13.359375,
  115.359375,
  0.11580658269,
  0.88419341731,
  4.748052255699,
  25.84375,
  0.516928657799),
 (0.5,
  9,
  13.359375,
  115.359375,
  0.11580658269,
  0.88419341731,
  4.748052255699,
  25.84375,
  0.516928657799),
 (0.5,
  10,
  13.3583984375,
  115.3583984375,
  0.115799097581,
  0.884200902419,
  4.74804379027,
  25.8447265625,
  0.516871339505),
 (1.0,
  1,
  35.0,
  137.0,
  0.255474452555,
  0.744525547445,
  4.919980925828,
  35.0,
  1.0),
 (1.0,
  2,
  12.0,
  114.0,
  0.105263157895,
  0.894736842105,
  4.736198448394,
  58.0,
  0.206896551724),
 (1.0,
  3,
  27.0,
  129.0,
  0.209302325581,
  0.790697674419,
  4.859812404362,
  73.0,
  0.369863013699),
 (1.0,
  4,
  20.0,
  122.0,
  0.16393442623,
  0.83606557377,
  4.804021044733,
  80.0,
  0.25),
 (1.0,
  5,
  26.0,
  128.0,
  0.203125,
  0.796875,
  4.85203026392,
  86.0,
  0.302325581395),
 (1.0,
  6,
  23.0,
  125.0,
  0.184,
  0.816,
  4.828313737302,
  89.0,
  0.258426966292),
 (1.0,
  7,
  28.0,
  130.0,
  0.215384615385,
  0.784615384615,
  4.867534450456,
  94.0,
  0.297872340426),
 (1.0,
  8,
  26.0,
  128.0,
  0.203125,
  0.796875,
  4.85203026392,
  96.0,
  0.270833333333),
 (1.0,
  9,
  26.0,
  128.0,
  0.203125,
  0.796875,
  4.85203026392,
  96.0,
  0.270833333333),
 (1.0,
  10,
  25.0,
  127.0,
  0.196850393701,
  0.803149606299,
  4.844187086459,
  97.0,
  0.257731958763),
 (2.0,
  1,
  70.0,
  172.0,
  0.406976744186,
  0.593023255814,
  5.147494476813,
  70.0,
  1.0),
 (2.0,
  2,
  -22.0,
  80.0,
  -0.275,
  1.275,
  4.382026634674,
  162.0,
  0.135802469136),
 (2.0,
  3,
  98.0,
  200.0,
  0.49,
  0.51,
  5.298317366548,
  282.0,
  0.347517730496),
 (2.0,
  4,
  -14.0,
  88.0,
  -0.159090909091,
  1.159090909091,
  4.477336814478,
  394.0,
  0.035532994924),
 (2.0,
  5,
  178.0,
  280.0,
  0.635714285714,
  0.364285714286,
  5.634789603169,
  586.0,
  0.303754266212),
 (2.0,
  6,
  -14.0,
  88.0,
  -0.159090909091,
  1.159090909091,
  4.477336814478,
  778.0,
  0.017994858612),
 (2.0,
  7,
  626.0,
  728.0,
  0.85989010989,
  0.14010989011,
  6.590301048197,
  1418.0,
  0.441466854725),
 (2.0,
  8,
  114.0,
  216.0,
  0.527777777778,
  0.472222222222,
  5.375278407684,
  1930.0,
  0.059067357513),
 (2.0,
  9,
  114.0,
  216.0,
  0.527777777778,
  0.472222222222,
  5.375278407684,
  1930.0,
  0.059067357513),
 (2.0,
  10,
  -910.0,
  -808.0,
  0.0,
  0.0,
  0.0,
  2954.0,
  0.308056872038),
 (4.0,
  1,
  140.0,
  242.0,
  0.578512396694,
  0.421487603306,
  5.488937726157,
  140.0,
  1.0),
 (4.0,
  2,
  -228.0,
  -126.0,
  0.0,
  0.0,
  0.0,
  508.0,
  0.448818897638),
 (4.0,
  3,
  732.0,
  834.0,
  0.877697841727,
  0.122302158273,
  6.726233402359,
  1468.0,
  0.49863760218),
 (4.0,
  4,
  -1060.0,
  -958.0,
  0.0,
  0.0,
  0.0,
  3260.0,
  0.325153374233),
 (4.0,
  5,
  5084.0,
  5186.0,
  0.980331662167,
  0.019668337833,
  8.553717966099,
  9404.0,
  0.540621012335),
 (4.0,
  6,
  -7204.0,
  -7102.0,
  0.0,
  0.0,
  0.0,
  21692.0,
  0.332104001475),
 (4.0,
  7,
  74716.0,
  74818.0,
  0.998636691705,
  0.001363308295,
  11.222813776724,
  103612.0,
  0.72111338455),
 (4.0,
  8,
  -56356.0,
  -56254.0,
  0.0,
  0.0,
  0.0,
  234684.0,
  0.240135671797),
 (4.0,
  9,
  -56356.0,
  -56254.0,
  0.0,
  0.0,
  0.0,
  234684.0,
  0.240135671797),
 (4.0,
  10,
  -1104932.0,
  -1104830.0,
  0.0,
  0.0,
  0.0,
  1283260.0,
  0.861035176036)]
EXPECTED_PAIRWISE_T = [(0.25,
  0.5,
  -5.833466529846,
  0.949431800295,
  -5.833466529846,
  0.56331093453),
 (0.25,
  1.0,
  -17.475068092346,
  0.862401038643,
  -17.475068092346,
  0.300997276306),
 (0.25,
  2.0,
  917.524931907654,
  0.0,
  917.524931907654,
  0.0),
 (0.25,
  4.0,
  1104939.5249319077,
  0.0,
  1104939.5249319077,
  0.0),
 (0.5,
  1.0,
  -11.6416015625,
  0.908333845965,
  -11.6416015625,
  0.5343359375),
 (0.5,
  2.0,
  923.3583984375,
  0.0,
  923.3583984375,
  0.0),
 (0.5,
  4.0,
  1104945.3583984375,
  0.0,
  1104945.3583984375,
  0.0),
 (1.0, 2.0, 935.0, 0.0, 935.0, 0.0),
 (1.0, 4.0, 1104957.0, 0.0, 1104957.0, 0.0),
 (2.0, 4.0, 1104022.0, 0.0, 1104022.0, 0.0)]
EXPECTED_SUCCESSIVE_K = [(0.25,
  2,
  -1.4375,
  0.987020316027,
  -1.4375,
  0.835714285714),
 (0.25,
  3,
  0.234375,
  1.002144082333,
  0.234375,
  1.032051282051),
 (0.25,
  4,
  -0.02734375,
  0.999750392241,
  -0.02734375,
  0.996376811594),
 (0.25,
  5,
  0.005859375,
  1.000053500731,
  0.005859375,
  1.000779220779),
 (0.25,
  6,
  -0.000732421875,
  0.999993312766,
  -0.000732421875,
  0.999902673242),
 (0.25,
  7,
  0.000305175781,
  1.000002786366,
  0.000305175781,
  1.000040556763),
 (0.25,
  8,
  -3.0517578e-05,
  0.999999721364,
  -3.0517578e-05,
  0.999995944488),
 (0.25, 9, 0.0, 1.0, 0.0, 1.0),
 (0.25,
  10,
  -9.53674e-07,
  0.999999991293,
  -9.53674e-07,
  0.999999873265),
 (0.5,
  2,
  -5.75,
  0.951882845188,
  -5.75,
  0.671428571429),
 (0.5,
  3,
  1.875,
  1.016483516484,
  1.875,
  1.159574468085),
 (0.5,
  4,
  -0.4375,
  0.996216216216,
  -0.4375,
  0.967889908257),
 (0.5,
  5,
  0.1875,
  1.001627780792,
  0.1875,
  1.014218009479),
 (0.5,
  6,
  -0.046875,
  0.999593716143,
  -0.046875,
  0.996495327103),
 (0.5,
  7,
  0.0390625,
  1.000338707492,
  0.0390625,
  1.002930832356),
 (0.5,
  8,
  -0.0078125,
  0.999932281438,
  -0.0078125,
  0.999415546464),
 (0.5, 9, 0.0, 1.0, 0.0, 1.0),
 (0.5,
  10,
  -0.0009765625,
  0.999991534607,
  -0.0009765625,
  0.999926900585),
 (1.0,
  2,
  -23.0,
  0.832116788321,
  -23.0,
  0.342857142857),
 (1.0, 3, 15.0, 1.131578947368, 15.0, 2.25),
 (1.0,
  4,
  -7.0,
  0.945736434109,
  -7.0,
  0.740740740741),
 (1.0, 5, 6.0, 1.049180327869, 6.0, 1.3),
 (1.0, 6, -3.0, 0.9765625, -3.0, 0.884615384615),
 (1.0, 7, 5.0, 1.04, 5.0, 1.217391304348),
 (1.0,
  8,
  -2.0,
  0.984615384615,
  -2.0,
  0.928571428571),
 (1.0, 9, 0.0, 1.0, 0.0, 1.0),
 (1.0, 10, -1.0, 0.9921875, -1.0, 0.961538461538),
 (2.0,
  2,
  -92.0,
  0.46511627907,
  -92.0,
  -0.314285714286),
 (2.0, 3, 120.0, 2.5, 120.0, 0.0),
 (2.0, 4, -112.0, 0.44, -112.0, -0.142857142857),
 (2.0, 5, 192.0, 3.181818181818, 192.0, 0.0),
 (2.0,
  6,
  -192.0,
  0.314285714286,
  -192.0,
  -0.078651685393),
 (2.0, 7, 640.0, 8.272727272727, 640.0, 0.0),
 (2.0,
  8,
  -512.0,
  0.296703296703,
  -512.0,
  0.182108626198),
 (2.0, 9, 0.0, 1.0, 0.0, 1.0),
 (2.0,
  10,
  -1024.0,
  -3.740740740741,
  -1024.0,
  -7.982456140351),
 (4.0,
  2,
  -368.0,
  -0.520661157025,
  -368.0,
  -1.628571428571),
 (4.0, 3, 960.0, 0.0, 960.0, 0.0),
 (4.0,
  4,
  -1792.0,
  -1.148681055156,
  -1792.0,
  -1.448087431694),
 (4.0, 5, 6144.0, 0.0, 6144.0, 0.0),
 (4.0,
  6,
  -12288.0,
  -1.369456228307,
  -12288.0,
  -1.416994492526),
 (4.0, 7, 81920.0, 0.0, 81920.0, 0.0),
 (4.0,
  8,
  -131072.0,
  -0.751877890347,
  -131072.0,
  -0.754269500509),
 (4.0, 9, 0.0, 0.0, 0.0, 0.0),
 (4.0, 10, -1048576.0, 0.0, -1048576.0, 0.0)]
EXPECTED_DAMPED = [(0.5,
  26.716796875,
  128.716796875,
  1.716796875,
  1.01351808563),
 (0.75,
  24.968738555908,
  126.968738555908,
  -0.031261444092,
  0.999753846897),
 (0.9,
  24.825320711,
  126.825320711,
  -0.174679289,
  0.998624572528)]
EXPECTED_SENSITIVITY = [('v1+1',
  26.0,
  128.0,
  1.0,
  1.04,
  1.0,
  1.007874015748),
 ('v1-1',
  24.0,
  126.0,
  -1.0,
  0.96,
  -1.0,
  0.992125984252),
 ('v2+1',
  24.0,
  126.0,
  -1.0,
  0.96,
  -1.0,
  0.992125984252),
 ('v2-1',
  26.0,
  128.0,
  1.0,
  1.04,
  1.0,
  1.007874015748),
 ('v3+1',
  26.0,
  128.0,
  1.0,
  1.04,
  1.0,
  1.007874015748),
 ('v3-1',
  24.0,
  126.0,
  -1.0,
  0.96,
  -1.0,
  0.992125984252)]
EXPECTED_PRIMARY = 127.0
EXPECTED_COMPARATORS = (128.630434782609,
 126.791666666667,
 139.4711885299,
 145.63350167246,
 158.392302712775,
 127.0,
 85.066567696953,
 136.898550724638,
 148.895458375463,
 118.865007843543,
 113.516129032258,
 17.284030511624,
 5.491495400993,
 0.295652173913)
EXPECTED_COMPARATOR_PAIRWISE = [('chao1', 1.630434782609, 1.012838069154),
 ('chao1_bc', -0.208333333333, 0.998359580052),
 ('zelterman', 12.4711885299, 1.098198334881),
 ('chao_bunge10', 18.63350167246, 1.14672048561),
 ('chao_lee', 31.392302712775, 1.247183485927),
 ('efron_thisted10', 0.0, 1.0),
 ('chao_shen_eff',
  -41.933432303047,
  0.669815493677),
 ('jackknife1', 9.898550724638, 1.077941344288),
 ('jackknife2', 21.895458375463, 1.172405184059),
 ('bootstrap', -8.134992156457, 0.93594494365),
 ('good_turing_v_over_c',
  -13.483870967742,
  0.893827787656),
 ('margalef', -109.715969488376, 0.136094728438),
 ('menhinick', -121.508504599007, 0.043240121268),
 ('ttr', -126.704347826087, 0.002327969873)]
EXPECTED_SHARES = (0.343137254902,
 0.225490196078,
 0.656862745098,
 0.101449275362,
 0.133333333333)
EXPECTED_SPECTRUM = [(1,
  35,
  0.343137254902,
  0.101449275362,
  0.343137254902,
  0.101449275362,
  35.0,
  35.0),
 (2,
  23,
  0.225490196078,
  0.133333333333,
  0.56862745098,
  0.234782608696,
  -23.0,
  12.0),
 (3,
  15,
  0.147058823529,
  0.130434782609,
  0.71568627451,
  0.365217391304,
  15.0,
  27.0),
 (4,
  7,
  0.06862745098,
  0.08115942029,
  0.78431372549,
  0.446376811594,
  -7.0,
  20.0),
 (5,
  6,
  0.058823529412,
  0.086956521739,
  0.843137254902,
  0.533333333333,
  6.0,
  26.0),
 (6,
  3,
  0.029411764706,
  0.052173913043,
  0.872549019608,
  0.585507246377,
  -3.0,
  23.0),
 (7,
  5,
  0.049019607843,
  0.101449275362,
  0.921568627451,
  0.686956521739,
  5.0,
  28.0),
 (8,
  2,
  0.019607843137,
  0.046376811594,
  0.941176470588,
  0.733333333333,
  -2.0,
  26.0),
 (9,
  0,
  0.0,
  0.0,
  0.941176470588,
  0.733333333333,
  0.0,
  26.0),
 (10,
  1,
  0.009803921569,
  0.028985507246,
  0.950980392157,
  0.76231884058,
  -1.0,
  25.0),
 ('gt10',
  5,
  0.049019607843,
  0.23768115942,
  1.0,
  1.0,
  -1.0,
  24.0)]
EXPECTED_ELIGIBLE = (44,
 (-1.295454545455, -2.0, -2.0, 0.0),
 (0.989799570508,
  0.984251968504,
  0.984251968504,
  1.0),
 (-0.613636363636, -2.0, -2.0, 2.0),
 [(26,
   ['abs',
    'args',
    'basename',
    'count',
    'dict',
    'digest',
    'digests',
    'fail_mm',
    'fieldnames',
    'header',
    'high',
    'line',
    'list',
    'low',
    'match',
    'paths',
    'rank',
    'raw',
    'reader',
    'self_test',
    'sorted',
    'summarize',
    'sys',
    't',
    'thresholds',
    'warn_mm']),
  (5,
   ['float', 'path', 'stats', 'str', 'values']),
  (0, []),
  (13,
   ['COLUMN',
    'ValueError',
    'add_argument',
    'handle',
    'int',
    'len',
    'ordered',
    'os',
    'parser',
    'print',
    'seed_label',
    'seen',
    'worst']),
  (0, []),
  (0, [])],
 [('path', 26, -1.0, 0.0),
  ('values', 18, -1.0, 0.0),
  ('stats', 15, -1.0, 0.0),
  ('str', 12, -1.0, 0.0),
  ('float', 11, -1.0, -1.0),
  ('print', 10, 0.0, 2.0),
  ('ordered', 8, 0.0, 2.0),
  ('os', 8, 0.0, 2.0),
  ('digest', 7, -2.0, -2.0),
  ('fail_mm', 7, -2.0, -2.0)],
 [('abs', 3, -2.0, -2.0),
  ('count', 3, -2.0, -2.0),
  ('dict', 3, -2.0, -2.0),
  ('digests', 3, -2.0, -2.0),
  ('fieldnames', 3, -2.0, -2.0),
  ('header', 3, -2.0, -2.0),
  ('high', 3, -2.0, -2.0),
  ('line', 3, -2.0, -2.0),
  ('match', 3, -2.0, -2.0),
  ('raw', 3, -2.0, -2.0)],
 [('COLUMN',
   6,
   0.017391304348,
   129.0,
   2.0,
   1.015748031496,
   127.0,
   0.0,
   1.0),
  ('ValueError',
   4,
   0.011594202899,
   129.0,
   2.0,
   1.015748031496,
   127.0,
   0.0,
   1.0),
  ('abs',
   3,
   0.008695652174,
   125.0,
   -2.0,
   0.984251968504,
   125.0,
   -2.0,
   0.984251968504),
  ('add_argument',
   4,
   0.011594202899,
   129.0,
   2.0,
   1.015748031496,
   127.0,
   0.0,
   1.0),
  ('args',
   5,
   0.014492753623,
   125.0,
   -2.0,
   0.984251968504,
   125.0,
   -2.0,
   0.984251968504),
  ('basename',
   5,
   0.014492753623,
   125.0,
   -2.0,
   0.984251968504,
   125.0,
   -2.0,
   0.984251968504),
  ('count',
   3,
   0.008695652174,
   125.0,
   -2.0,
   0.984251968504,
   125.0,
   -2.0,
   0.984251968504),
  ('dict',
   3,
   0.008695652174,
   125.0,
   -2.0,
   0.984251968504,
   125.0,
   -2.0,
   0.984251968504),
  ('digest',
   7,
   0.020289855072,
   125.0,
   -2.0,
   0.984251968504,
   125.0,
   -2.0,
   0.984251968504),
  ('digests',
   3,
   0.008695652174,
   125.0,
   -2.0,
   0.984251968504,
   125.0,
   -2.0,
   0.984251968504),
  ('fail_mm',
   7,
   0.020289855072,
   125.0,
   -2.0,
   0.984251968504,
   125.0,
   -2.0,
   0.984251968504),
  ('fieldnames',
   3,
   0.008695652174,
   125.0,
   -2.0,
   0.984251968504,
   125.0,
   -2.0,
   0.984251968504),
  ('float',
   11,
   0.031884057971,
   126.0,
   -1.0,
   0.992125984252,
   126.0,
   -1.0,
   0.992125984252),
  ('handle',
   4,
   0.011594202899,
   129.0,
   2.0,
   1.015748031496,
   127.0,
   0.0,
   1.0),
  ('header',
   3,
   0.008695652174,
   125.0,
   -2.0,
   0.984251968504,
   125.0,
   -2.0,
   0.984251968504),
  ('high',
   3,
   0.008695652174,
   125.0,
   -2.0,
   0.984251968504,
   125.0,
   -2.0,
   0.984251968504),
  ('int',
   4,
   0.011594202899,
   129.0,
   2.0,
   1.015748031496,
   127.0,
   0.0,
   1.0),
  ('len',
   4,
   0.011594202899,
   129.0,
   2.0,
   1.015748031496,
   127.0,
   0.0,
   1.0),
  ('line',
   3,
   0.008695652174,
   125.0,
   -2.0,
   0.984251968504,
   125.0,
   -2.0,
   0.984251968504),
  ('list',
   7,
   0.020289855072,
   125.0,
   -2.0,
   0.984251968504,
   125.0,
   -2.0,
   0.984251968504),
  ('low',
   5,
   0.014492753623,
   125.0,
   -2.0,
   0.984251968504,
   125.0,
   -2.0,
   0.984251968504),
  ('match',
   3,
   0.008695652174,
   125.0,
   -2.0,
   0.984251968504,
   125.0,
   -2.0,
   0.984251968504),
  ('ordered',
   8,
   0.023188405797,
   129.0,
   2.0,
   1.015748031496,
   127.0,
   0.0,
   1.0),
  ('os',
   8,
   0.023188405797,
   129.0,
   2.0,
   1.015748031496,
   127.0,
   0.0,
   1.0),
  ('parser',
   6,
   0.017391304348,
   129.0,
   2.0,
   1.015748031496,
   127.0,
   0.0,
   1.0),
  ('path',
   26,
   0.075362318841,
   127.0,
   0.0,
   1.0,
   126.0,
   -1.0,
   0.992125984252),
  ('paths',
   5,
   0.014492753623,
   125.0,
   -2.0,
   0.984251968504,
   125.0,
   -2.0,
   0.984251968504),
  ('print',
   10,
   0.028985507246,
   129.0,
   2.0,
   1.015748031496,
   127.0,
   0.0,
   1.0),
  ('rank',
   5,
   0.014492753623,
   125.0,
   -2.0,
   0.984251968504,
   125.0,
   -2.0,
   0.984251968504),
  ('raw',
   3,
   0.008695652174,
   125.0,
   -2.0,
   0.984251968504,
   125.0,
   -2.0,
   0.984251968504),
  ('reader',
   5,
   0.014492753623,
   125.0,
   -2.0,
   0.984251968504,
   125.0,
   -2.0,
   0.984251968504),
  ('seed_label',
   4,
   0.011594202899,
   129.0,
   2.0,
   1.015748031496,
   127.0,
   0.0,
   1.0),
  ('seen',
   4,
   0.011594202899,
   129.0,
   2.0,
   1.015748031496,
   127.0,
   0.0,
   1.0),
  ('self_test',
   3,
   0.008695652174,
   125.0,
   -2.0,
   0.984251968504,
   125.0,
   -2.0,
   0.984251968504),
  ('sorted',
   3,
   0.008695652174,
   125.0,
   -2.0,
   0.984251968504,
   125.0,
   -2.0,
   0.984251968504),
  ('stats',
   15,
   0.04347826087,
   127.0,
   0.0,
   1.0,
   126.0,
   -1.0,
   0.992125984252),
  ('str',
   12,
   0.034782608696,
   127.0,
   0.0,
   1.0,
   126.0,
   -1.0,
   0.992125984252),
  ('summarize',
   3,
   0.008695652174,
   125.0,
   -2.0,
   0.984251968504,
   125.0,
   -2.0,
   0.984251968504),
  ('sys',
   3,
   0.008695652174,
   125.0,
   -2.0,
   0.984251968504,
   125.0,
   -2.0,
   0.984251968504),
  ('t',
   7,
   0.020289855072,
   125.0,
   -2.0,
   0.984251968504,
   125.0,
   -2.0,
   0.984251968504),
  ('thresholds',
   7,
   0.020289855072,
   125.0,
   -2.0,
   0.984251968504,
   125.0,
   -2.0,
   0.984251968504),
  ('values',
   18,
   0.052173913043,
   127.0,
   0.0,
   1.0,
   126.0,
   -1.0,
   0.992125984252),
  ('warn_mm',
   3,
   0.008695652174,
   125.0,
   -2.0,
   0.984251968504,
   125.0,
   -2.0,
   0.984251968504),
  ('worst',
   6,
   0.017391304348,
   129.0,
   2.0,
   1.015748031496,
   127.0,
   0.0,
   1.0)])
EXPECTED_SUMMARY = [0.295652173913,
 3.382352941176,
 2.0,
 3.741772982411]
EXPECTED_BANDS = {'above_mean': ['COLUMN',
                'ValueError',
                'add_argument',
                'args',
                'basename',
                'digest',
                'fail_mm',
                'float',
                'handle',
                'int',
                'len',
                'list',
                'low',
                'ordered',
                'os',
                'parser',
                'path',
                'paths',
                'print',
                'rank',
                'reader',
                'seed_label',
                'seen',
                'stats',
                'str',
                't',
                'thresholds',
                'values',
                'worst'],
 'at_mean': [],
 'below_mean': ['ArgumentParser',
                'DictReader',
                'OSError',
                '__doc__',
                '__file__',
                '__name__',
                'abs',
                'abspath',
                'action',
                'append',
                'argparse',
                'argv',
                'ceil',
                'chunk',
                'count',
                'csv',
                'default',
                'default_paths',
                'description',
                'dict',
                'digests',
                'dirname',
                'encoding',
                'exc',
                'exit',
                'fieldnames',
                'file',
                'file_digest',
                'floor',
                'format',
                'get',
                'glob',
                'group',
                'hashlib',
                'header',
                'help',
                'here',
                'hexdigest',
                'high',
                'items',
                'iter',
                'join',
                'line',
                'main',
                'match',
                'math',
                'max',
                'md5',
                'nargs',
                'newline',
                'open',
                'parse_args',
                'pattern',
                'pct',
                'percentile',
                'raw',
                're',
                'read',
                'read_closure',
                'report',
                'row',
                'search',
                'self_test',
                'sorted',
                'stderr',
                'strip',
                'sum',
                'summarize',
                'sys',
                'type',
                'update',
                'v',
                'warn_mm']}
EXPECTED_BAND_COUNTS = {'above_mean': 29, 'at_mean': 0, 'below_mean': 73}
EXPECTED_TOP_SHARES = [0.075362318841, 0.23768115942, 0.353623188406]
EXPECTED_TOP10 = [(1, 'path', 26),
 (2, 'values', 18),
 (3, 'stats', 15),
 (4, 'str', 12),
 (5, 'float', 11),
 (6, 'print', 10),
 (7, 'ordered', 8),
 (8, 'os', 8),
 (9, 'digest', 7),
 (10, 'fail_mm', 7)]
EXPECTED_BOTTOM10 = [(1, 'ArgumentParser', 1),
 (2, 'DictReader', 1),
 (3, 'OSError', 1),
 (4, '__doc__', 1),
 (5, '__file__', 1),
 (6, '__name__', 1),
 (7, 'abspath', 1),
 (8, 'action', 1),
 (9, 'append', 1),
 (10, 'argparse', 1)]
EXPECTED_FOF = {1: 35,
 2: 23,
 3: 15,
 4: 7,
 5: 6,
 6: 3,
 7: 5,
 8: 2,
 10: 1,
 11: 1,
 12: 1,
 15: 1,
 18: 1,
 26: 1}
EXPECTED_FIRST = 'COLUMN'
EXPECTED_LAST = 'main'
EXPECTED_SHA256 = (
    "8be901ba155e4de52dcae184d6c3db4b640894330599a14b61b982332f1ed7db")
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


def primary_from_freq(freq):
    freq = {x: f for x, f in freq.items() if f > 0}
    vk = vk_of(freq)
    unseen = sum(((-1) ** (k + 1)) * vk.get(k, 0)
                 for k in range(1, 11))
    return len(freq) + unseen


def comparators_raw(ids, primary):
    freq = frequencies(ids)
    n, v = len(ids), len(freq)
    labels = ("chao1", "chao1_bc", "zelterman",
              "chao_bunge10", "chao_lee",
              "efron_thisted10", "chao_shen_eff",
              "jackknife1", "jackknife2", "bootstrap",
              "good_turing_v_over_c", "margalef",
              "menhinick", "ttr")
    if not n or not v:
        return [(label, 0.0) for label in labels]
    vk = vk_of(freq)
    v1, v2 = vk.get(1, 0), vk.get(2, 0)
    chao1 = (v + v1 ** 2 / (2 * v2) if v2 > 0
             else v + v1 * (v1 - 1) / 2)
    chao1_bc = v + v1 * (v1 - 1) / (2 * (v2 + 1))
    lam = 2 * v2 / v1 if v1 else 0.0
    q = 1 - math.exp(-lam)
    zelterman = v / q if q > 0 else float(v)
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
    coverage = 1 - v1 / n
    if coverage > 0 and n > 1:
        kk = sum(f * (f - 1) for f in freq.values())
        gamma2 = max(v / coverage * kk / (n * (n - 1))
                     - 1.0, 0.0)
        chao_lee = v / coverage + v1 / coverage * gamma2
    else:
        chao_lee = float(v)
    h_cs = 0.0
    for f in freq.values():
        ph = coverage * f / n
        denom = 1 - (1 - ph) ** n
        if ph > 0 and denom > 0:
            h_cs -= ph * math.log(ph) / denom
    jack1 = v + v1 * (n - 1) / n
    jack2 = (v + v1 * (2 * n - 3) / n
             - v2 * (n - 2) ** 2 / (n * (n - 1))
             if n >= 2 else 0.0)
    bootstrap = v + sum((1 - f / n) ** n
                        for f in freq.values())
    good_turing = v / coverage if coverage > 0 \
        else float(v)
    return [
        ("chao1", chao1), ("chao1_bc", chao1_bc),
        ("zelterman", zelterman),
        ("chao_bunge10", chao_bunge),
        ("chao_lee", chao_lee),
        ("efron_thisted10", float(primary)),
        ("chao_shen_eff", math.exp(h_cs)),
        ("jackknife1", jack1), ("jackknife2", jack2),
        ("bootstrap", bootstrap),
        ("good_turing_v_over_c", good_turing),
        ("margalef", (v - 1) / math.log(n)
         if n > 1 else 0.0),
        ("menhinick", v / math.sqrt(n)),
        ("ttr", v / n),
    ]


def gt_profile(ids):
    freq = frequencies(ids)
    n, v = len(ids), len(freq)
    vk = vk_of(freq)
    ts = (0.25, 0.5, 1.0, 2.0, 4.0)

    def unseen(t, kk, vk_map=None):
        m = vk if vk_map is None else vk_map
        return sum(((-1) ** (k + 1)) * t ** k
                   * m.get(k, 0)
                   for k in range(1, kk + 1))

    grid, at_k10 = [], {}
    for t in ts:
        for kk in range(1, 11):
            u = unseen(t, kk)
            s = v + u
            cancel = sum(t ** k * vk.get(k, 0)
                         for k in range(1, kk + 1))
            grid.append((t, kk, r12(u), r12(s),
                         r12(ratio(u, s)),
                         r12(ratio(v, s)),
                         r12(math.log(s) if s > 0
                             else 0.0),
                         r12(cancel),
                         r12(ratio(abs(u), cancel))))
            if kk == 10:
                at_k10[t] = (u, s)
    primary_u, primary = at_k10[1.0]
    pairwise_t = []
    for i in range(len(ts)):
        for j in range(i + 1, len(ts)):
            ua, sa = at_k10[ts[i]]
            ub, sb = at_k10[ts[j]]
            pairwise_t.append(
                (ts[i], ts[j], r12(sa - sb),
                 r12(ratio(sa, sb)), r12(ua - ub),
                 r12(ratio(ua, ub))))
    successive = []
    for t in ts:
        for kk in range(2, 11):
            u = unseen(t, kk)
            u_prev = unseen(t, kk - 1)
            s, s_prev = v + u, v + u_prev
            successive.append(
                (t, kk, r12(s - s_prev),
                 r12(ratio(s, s_prev)),
                 r12(u - u_prev),
                 r12(ratio(u, u_prev))))
    damped = []
    for d in (0.5, 0.75, 0.9):
        u = sum(((-1) ** (k + 1)) * vk.get(k, 0)
                * d ** (k - 1) for k in range(1, 11))
        s = v + u
        damped.append((d, r12(u), r12(s),
                       r12(s - primary),
                       r12(ratio(s, primary))))
    sensitivity = []
    for k in (1, 2, 3):
        for delta in (1, -1):
            m = dict(vk)
            m[k] = (vk.get(k, 0) + 1 if delta > 0
                    else max(vk.get(k, 0) - 1, 0))
            label = "v%d%s" % (k, "+1" if delta > 0
                               else "-1")
            u = unseen(1.0, 10, m)
            s = v + u
            sensitivity.append(
                (label, r12(u), r12(s),
                 r12(u - primary_u),
                 r12(ratio(u, primary_u)),
                 r12(s - primary),
                 r12(ratio(s, primary))))
    comp_raw = comparators_raw(ids, primary)
    comparators = tuple(r12(val) for _, val in comp_raw)
    comp_pairwise = [
        (label, r12(val - primary),
         r12(ratio(val, primary)))
        for label, val in comp_raw]
    v1, v2 = vk.get(1, 0), vk.get(2, 0)
    shares = (r12(ratio(v1, v)), r12(ratio(v2, v)),
              r12(ratio(v - v1, v)), r12(ratio(v1, n)),
              r12(ratio(2 * v2, n)))
    spectrum = []
    cum_type = cum_token = cum_u = 0.0
    for k in range(1, 11):
        count = vk.get(k, 0)
        cum_type += ratio(count, v)
        cum_token += ratio(k * count, n)
        term = ((-1) ** (k + 1)) * count
        cum_u += term
        spectrum.append((k, count, r12(ratio(count, v)),
                         r12(ratio(k * count, n)),
                         r12(cum_type), r12(cum_token),
                         r12(term), r12(cum_u)))
    gt_freqs = [f for f in freq.values() if f > 10]
    gt_term = sum(((-1) ** (k + 1)) * count
                  for k, count in vk.items() if k > 10)
    spectrum.append(("gt10", len(gt_freqs),
                     r12(ratio(len(gt_freqs), v)),
                     r12(ratio(sum(gt_freqs), n)),
                     r12(ratio(v, v)), r12(ratio(n, n)),
                     r12(gt_term), r12(cum_u + gt_term)))
    eligible_ids = sorted(x for x, f in freq.items()
                          if f >= 3)
    per_id, raw_td, raw_tr, raw_od = [], {}, {}, {}
    for ident in eligible_ids:
        occ_freq = dict(freq)
        occ_freq[ident] -= 1
        type_freq = {x: f for x, f in freq.items()
                     if x != ident}
        occ_s = primary_from_freq(occ_freq)
        type_s = primary_from_freq(type_freq)
        raw_td[ident] = type_s - primary
        raw_tr[ident] = ratio(type_s, primary)
        raw_od[ident] = occ_s - primary
        per_id.append((ident, freq[ident],
                       r12(ratio(freq[ident], n)),
                       r12(occ_s), r12(raw_od[ident]),
                       r12(ratio(occ_s, primary)),
                       r12(type_s), r12(raw_td[ident]),
                       r12(raw_tr[ident])))
    if eligible_ids:
        band_defs = [lambda d: d < -1,
                     lambda d: -1 <= d < -0.1,
                     lambda d: -0.1 <= d < 0,
                     lambda d: 0 <= d < 0.1,
                     lambda d: 0.1 <= d < 1,
                     lambda d: d >= 1]
        bands_e = [sorted(x for x in eligible_ids
                          if test(raw_td[x]))
                   for test in band_defs]
        by_desc = sorted(eligible_ids,
                         key=lambda x: (-freq[x], x))
        by_asc = sorted(eligible_ids,
                        key=lambda x: (freq[x], x))

        def entry(x):
            return (x, freq[x], r12(raw_td[x]),
                    r12(raw_od[x]))

        eligible = (len(eligible_ids),
                    stats4([raw_td[x]
                            for x in eligible_ids]),
                    stats4([raw_tr[x]
                            for x in eligible_ids]),
                    stats4([raw_od[x]
                            for x in eligible_ids]),
                    [(len(b), b) for b in bands_e],
                    [entry(x) for x in by_desc[:10]],
                    [entry(x) for x in by_asc[:10]],
                    per_id)
    else:
        eligible = (0, (0.0,) * 4, (0.0,) * 4,
                    (0.0,) * 4, [(0, [])] * 6, [], [],
                    [])
    if n and v:
        vals = list(freq.values())
        summary = [r12(v / n), r12(n / v),
                   r12(median_of(vals)),
                   r12(pop_std(vals))]
        bands = {
            "above_mean": sorted(
                x for x, f in freq.items()
                if f * v > n),
            "at_mean": sorted(
                x for x, f in freq.items()
                if f * v == n),
            "below_mean": sorted(
                x for x, f in freq.items()
                if f * v < n)}
    else:
        summary = [0.0, 0.0, 0.0, 0.0]
        bands = {"above_mean": [], "at_mean": [],
                 "below_mean": []}
    return {"grid": grid, "pairwise_t": pairwise_t,
            "successive_k": successive,
            "damped": damped,
            "sensitivity": sensitivity,
            "primary": r12(primary),
            "comparators": comparators,
            "comparator_pairwise": comp_pairwise,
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
            r"closure_report identifier-good-toulmin",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(
        r"identifier-good-toulmin", t,
        flags=re.IGNORECASE)) for t in doc_texts())


def test_closure_report_identifier_good_toulmin_total():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_closure_report_identifier_good_toulmin_maximum():
    ids = identifier_stream()
    assert max(frequencies(ids).values()) == (
        EXPECTED_MAX_FREQUENCY)
    assert at_frequency(ids, EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED


def test_closure_report_identifier_good_toulmin_minimum():
    ids = identifier_stream()
    assert min(frequencies(ids).values()) == (
        EXPECTED_MIN_FREQUENCY)
    assert at_frequency(ids, EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED


def test_closure_report_identifier_good_toulmin_grid():
    profile = gt_profile(identifier_stream())
    assert profile["grid"] == EXPECTED_GRID
    assert len(EXPECTED_GRID) == 50
    assert profile["primary"] == EXPECTED_PRIMARY
    row = [r for r in EXPECTED_GRID
           if r[0] == 1.0 and r[1] == 10][0]
    assert row[3] == EXPECTED_PRIMARY
    assert abs(row[2] - (row[3] - EXPECTED_DISTINCT)) \
        < 1e-9


def test_closure_report_identifier_good_toulmin_pairwise():
    profile = gt_profile(identifier_stream())
    assert profile["pairwise_t"] == EXPECTED_PAIRWISE_T
    assert len(EXPECTED_PAIRWISE_T) == 10
    assert profile["successive_k"] == \
        EXPECTED_SUCCESSIVE_K
    assert len(EXPECTED_SUCCESSIVE_K) == 45


def test_closure_report_identifier_good_toulmin_damped():
    profile = gt_profile(identifier_stream())
    assert profile["damped"] == EXPECTED_DAMPED
    assert [r[0] for r in EXPECTED_DAMPED] == \
        [0.5, 0.75, 0.9]
    assert profile["sensitivity"] == \
        EXPECTED_SENSITIVITY
    assert [r[0] for r in EXPECTED_SENSITIVITY] == [
        "v1+1", "v1-1", "v2+1", "v2-1", "v3+1", "v3-1"]


def test_closure_report_identifier_good_toulmin_comparators():
    profile = gt_profile(identifier_stream())
    assert profile["comparators"] == EXPECTED_COMPARATORS
    assert len(EXPECTED_COMPARATORS) == 14
    assert profile["comparator_pairwise"] == \
        EXPECTED_COMPARATOR_PAIRWISE
    assert profile["shares"] == EXPECTED_SHARES
    assert EXPECTED_COMPARATORS[5] == EXPECTED_PRIMARY


def test_closure_report_identifier_good_toulmin_spectrum():
    profile = gt_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM
    assert [r[0] for r in EXPECTED_SPECTRUM] == [
        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, "gt10"]
    assert sum(r[1] for r in EXPECTED_SPECTRUM) == \
        EXPECTED_DISTINCT
    assert EXPECTED_SPECTRUM[-1][4] == 1.0
    assert EXPECTED_SPECTRUM[-1][5] == 1.0
    assert EXPECTED_SPECTRUM[9][7] == round(
        EXPECTED_PRIMARY - EXPECTED_DISTINCT, 12)


def test_closure_report_identifier_good_toulmin_eligible():
    profile = gt_profile(identifier_stream())
    assert profile["eligible"] == EXPECTED_ELIGIBLE


def test_closure_report_identifier_good_toulmin_eligible_ids():
    band_ids = []
    for count, band in EXPECTED_ELIGIBLE[4]:
        assert count == len(band)
        assert band == sorted(band)
        band_ids += band
    assert len(EXPECTED_ELIGIBLE[4]) == 6
    assert len(band_ids) == EXPECTED_ELIGIBLE[0]
    assert len(set(band_ids)) == len(band_ids)
    per_id = EXPECTED_ELIGIBLE[7]
    assert [e[0] for e in per_id] == sorted(band_ids)
    assert all(e[1] >= 3 for e in per_id)
    for entry in per_id:
        assert abs(entry[2] - entry[1]
                   / EXPECTED_TOTAL) < 1e-9
        assert abs(entry[4] - (entry[3]
                               - EXPECTED_PRIMARY)) < 1e-6
        assert abs(entry[7] - (entry[6]
                               - EXPECTED_PRIMARY)) < 1e-6


def test_closure_report_identifier_good_toulmin_eligible_order():
    top_f = [e[1] for e in EXPECTED_ELIGIBLE[5]]
    bottom_f = [e[1] for e in EXPECTED_ELIGIBLE[6]]
    assert top_f == sorted(top_f, reverse=True)
    assert bottom_f == sorted(bottom_f)
    for stats in EXPECTED_ELIGIBLE[1:4]:
        assert stats[2] <= stats[1] <= stats[3]
        assert stats[2] <= stats[0] <= stats[3]


def test_closure_report_identifier_good_toulmin_summary():
    profile = gt_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert abs(EXPECTED_SUMMARY[0]
               - EXPECTED_DISTINCT / EXPECTED_TOTAL) < 1e-9
    assert abs(EXPECTED_SUMMARY[1]
               - EXPECTED_TOTAL / EXPECTED_DISTINCT) < 1e-9


def test_closure_report_identifier_good_toulmin_bands():
    profile = gt_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v)
              for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_closure_report_identifier_good_toulmin_top_shares():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_closure_report_identifier_good_toulmin_top10():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    assert [(i + 1, ident, f) for i, (ident, f)
            in enumerate(ranked[:10])] == EXPECTED_TOP10


def test_closure_report_identifier_good_toulmin_bottom10():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    assert [(i + 1, ident, f) for i, (ident, f)
            in enumerate(ranked[:10])] == EXPECTED_BOTTOM10


def test_closure_report_identifier_good_toulmin_distribution():
    freq = frequencies(identifier_stream())
    dist = dict(sorted(Counter(freq.values()).items()))
    assert dist == EXPECTED_FOF
    assert sum(dist.values()) == EXPECTED_DISTINCT
    assert sum(f * c for f, c in dist.items()) == \
        EXPECTED_TOTAL


def test_closure_report_identifier_good_toulmin_probes():
    empty = gt_profile([])
    assert empty["primary"] == 0.0
    assert empty["comparators"] == (0.0,) * 14
    assert empty["eligible"][0] == 0
    assert empty["summary"] == [0.0, 0.0, 0.0, 0.0]
    single = gt_profile(["a"])
    assert single["primary"] == 2.0
    assert single["spectrum"][0][1] == 1
    repeated = gt_profile(["a"] * 20)
    assert repeated["primary"] == 1.0
    assert repeated["eligible"][0] == 1
    mixed = gt_profile(["a", "b", "a", "c", "a", "b"])
    assert mixed["primary"] == 4.0
    assert mixed["comparators"][5] == 4.0


def test_closure_report_identifier_good_toulmin_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
