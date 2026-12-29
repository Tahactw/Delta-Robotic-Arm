"""Static parity contract (#5895): scripts/config_check.py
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
EXPECTED_GRID = [(0.25,
  1,
  7.75,
  139.75,
  0.055456171735,
  0.944543828265,
  4.939855112035,
  7.75,
  1.0),
 (0.25,
  2,
  5.75,
  137.75,
  0.041742286751,
  0.958257713249,
  4.925440448033,
  9.75,
  0.589743589744),
 (0.25,
  3,
  6.046875,
  138.046875,
  0.043803056027,
  0.956196943973,
  4.927593301394,
  10.046875,
  0.601866251944),
 (0.25,
  4,
  6.015625,
  138.015625,
  0.043586550436,
  0.956413449564,
  4.927366903385,
  10.078125,
  0.596899224806),
 (0.25,
  5,
  6.0283203125,
  138.0283203125,
  0.043674517656,
  0.956325482344,
  4.927458883758,
  10.0908203125,
  0.597406367947),
 (0.25,
  6,
  6.026611328125,
  138.026611328125,
  0.043662676857,
  0.956337323143,
  4.927446502278,
  10.092529296875,
  0.597135876533),
 (0.25,
  7,
  6.026977539062,
  138.026977539062,
  0.043665214196,
  0.956334785804,
  4.927449155465,
  10.092895507812,
  0.597150494068),
 (0.25,
  8,
  6.026931762695,
  138.026931762695,
  0.043664897029,
  0.956335102971,
  4.927448823817,
  10.09294128418,
  0.597143250218),
 (0.25,
  9,
  6.026954650879,
  138.026954650879,
  0.043665055613,
  0.956334944387,
  4.927448989641,
  10.092964172363,
  0.597144163791),
 (0.25,
  10,
  6.026954650879,
  138.026954650879,
  0.043665055613,
  0.956334944387,
  4.927448989641,
  10.092964172363,
  0.597144163791),
 (0.5,
  1,
  15.5,
  147.5,
  0.105084745763,
  0.894915254237,
  4.99382817578,
  15.5,
  1.0),
 (0.5,
  2,
  7.5,
  139.5,
  0.05376344086,
  0.94623655914,
  4.938064601261,
  23.5,
  0.31914893617),
 (0.5,
  3,
  9.875,
  141.875,
  0.069603524229,
  0.930396475771,
  4.954946388236,
  25.875,
  0.381642512077),
 (0.5,
  4,
  9.375,
  141.375,
  0.066312997347,
  0.933687002653,
  4.951415934436,
  26.375,
  0.355450236967),
 (0.5,
  5,
  9.78125,
  141.78125,
  0.068988318272,
  0.931011681728,
  4.954285376864,
  26.78125,
  0.365227537923),
 (0.5,
  6,
  9.671875,
  141.671875,
  0.068269548914,
  0.931730451086,
  4.953513644286,
  26.890625,
  0.359674607786),
 (0.5,
  7,
  9.71875,
  141.71875,
  0.068577728776,
  0.931422271224,
  4.95384445975,
  26.9375,
  0.360788863109),
 (0.5,
  8,
  9.70703125,
  141.70703125,
  0.068500702925,
  0.931499297075,
  4.953761766143,
  26.94921875,
  0.360197130019),
 (0.5,
  9,
  9.71875,
  141.71875,
  0.068577728776,
  0.931422271224,
  4.95384445975,
  26.9609375,
  0.360475224573),
 (0.5,
  10,
  9.71875,
  141.71875,
  0.068577728776,
  0.931422271224,
  4.95384445975,
  26.9609375,
  0.360475224573),
 (1.0,
  1,
  31.0,
  163.0,
  0.19018404908,
  0.80981595092,
  5.093750200807,
  31.0,
  1.0),
 (1.0,
  2,
  -1.0,
  131.0,
  -0.007633587786,
  1.007633587786,
  4.875197323201,
  63.0,
  0.015873015873),
 (1.0,
  3,
  18.0,
  150.0,
  0.12,
  0.88,
  5.010635294096,
  82.0,
  0.219512195122),
 (1.0,
  4,
  10.0,
  142.0,
  0.070422535211,
  0.929577464789,
  4.955827057601,
  90.0,
  0.111111111111),
 (1.0,
  5,
  23.0,
  155.0,
  0.148387096774,
  0.851612903226,
  5.043425116919,
  103.0,
  0.223300970874),
 (1.0,
  6,
  16.0,
  148.0,
  0.108108108108,
  0.891891891892,
  4.997212273764,
  110.0,
  0.145454545455),
 (1.0,
  7,
  22.0,
  154.0,
  0.142857142857,
  0.857142857143,
  5.036952602414,
  116.0,
  0.189655172414),
 (1.0,
  8,
  19.0,
  151.0,
  0.12582781457,
  0.87417218543,
  5.017279836815,
  119.0,
  0.159663865546),
 (1.0,
  9,
  25.0,
  157.0,
  0.15923566879,
  0.84076433121,
  5.056245805348,
  125.0,
  0.2),
 (1.0,
  10,
  25.0,
  157.0,
  0.15923566879,
  0.84076433121,
  5.056245805348,
  125.0,
  0.2),
 (2.0,
  1,
  62.0,
  194.0,
  0.319587628866,
  0.680412371134,
  5.267858159063,
  62.0,
  1.0),
 (2.0,
  2,
  -66.0,
  66.0,
  -1.0,
  2.0,
  4.189654742026,
  190.0,
  0.347368421053),
 (2.0,
  3,
  86.0,
  218.0,
  0.394495412844,
  0.605504587156,
  5.384495062789,
  342.0,
  0.251461988304),
 (2.0,
  4,
  -42.0,
  90.0,
  -0.466666666667,
  1.466666666667,
  4.49980967033,
  470.0,
  0.089361702128),
 (2.0,
  5,
  374.0,
  506.0,
  0.739130434783,
  0.260869565217,
  6.226536669287,
  886.0,
  0.422121896163),
 (2.0,
  6,
  -74.0,
  58.0,
  -1.275862068966,
  2.275862068966,
  4.060443010546,
  1334.0,
  0.055472263868),
 (2.0,
  7,
  694.0,
  826.0,
  0.8401937046,
  0.1598062954,
  6.716594773521,
  2102.0,
  0.330161750714),
 (2.0,
  8,
  -74.0,
  58.0,
  -1.275862068966,
  2.275862068966,
  4.060443010546,
  2870.0,
  0.025783972125),
 (2.0,
  9,
  2998.0,
  3130.0,
  0.957827476038,
  0.042172523962,
  8.048788283534,
  5942.0,
  0.504543924605),
 (2.0,
  10,
  2998.0,
  3130.0,
  0.957827476038,
  0.042172523962,
  8.048788283534,
  5942.0,
  0.504543924605),
 (4.0,
  1,
  124.0,
  256.0,
  0.484375,
  0.515625,
  5.54517744448,
  124.0,
  1.0),
 (4.0,
  2,
  -388.0,
  -256.0,
  0.0,
  0.0,
  0.0,
  636.0,
  0.610062893082),
 (4.0,
  3,
  828.0,
  960.0,
  0.8625,
  0.1375,
  6.866933284462,
  1852.0,
  0.447084233261),
 (4.0,
  4,
  -1220.0,
  -1088.0,
  0.0,
  0.0,
  0.0,
  3900.0,
  0.312820512821),
 (4.0,
  5,
  12092.0,
  12224.0,
  0.989201570681,
  0.010798429319,
  9.411156511406,
  17212.0,
  0.70253311643),
 (4.0,
  6,
  -16580.0,
  -16448.0,
  0.0,
  0.0,
  0.0,
  45884.0,
  0.361346002964),
 (4.0,
  7,
  81724.0,
  81856.0,
  0.998387412041,
  0.001612587959,
  11.312716884939,
  144188.0,
  0.56678780481),
 (4.0,
  8,
  -114884.0,
  -114752.0,
  0.0,
  0.0,
  0.0,
  340796.0,
  0.337104895597),
 (4.0,
  9,
  1457980.0,
  1458112.0,
  0.999909471975,
  9.0528025e-05,
  14.192653006159,
  1913660.0,
  0.761880375824),
 (4.0,
  10,
  1457980.0,
  1458112.0,
  0.999909471975,
  9.0528025e-05,
  14.192653006159,
  1913660.0,
  0.761880375824)]
EXPECTED_PAIRWISE_T = [(0.25,
  0.5,
  -3.691795349121,
  0.973949845387,
  -3.691795349121,
  0.620136812952),
 (0.25,
  1.0,
  -18.973045349121,
  0.879152577394,
  -18.973045349121,
  0.241078186035),
 (0.25,
  2.0,
  -2991.973045349121,
  0.044098068579,
  -2991.973045349121,
  0.0020103251),
 (0.25,
  4.0,
  -1457973.9730453491,
  9.4661422e-05,
  -1457973.9730453491,
  4.13377e-06),
 (0.5,
  1.0,
  -15.28125,
  0.902667197452,
  -15.28125,
  0.38875),
 (0.5,
  2.0,
  -2988.28125,
  0.045277555911,
  -2988.28125,
  0.003241744496),
 (0.5,
  4.0,
  -1457970.28125,
  9.7193323e-05,
  -1457970.28125,
  6.665901e-06),
 (1.0,
  2.0,
  -2973.0,
  0.050159744409,
  -2973.0,
  0.008338892595),
 (1.0,
  4.0,
  -1457955.0,
  0.000107673485,
  -1457955.0,
  1.7147012e-05),
 (2.0,
  4.0,
  -1454982.0,
  0.002146611509,
  -1454982.0,
  0.002056269633)]
EXPECTED_SUCCESSIVE_K = [(0.25,
  2,
  -2.0,
  0.985688729875,
  -2.0,
  0.741935483871),
 (0.25,
  3,
  0.296875,
  1.002155172414,
  0.296875,
  1.051630434783),
 (0.25,
  4,
  -0.03125,
  0.999773627617,
  -0.03125,
  0.994832041344),
 (0.25,
  5,
  0.0126953125,
  1.000091984603,
  0.0126953125,
  1.00211038961),
 (0.25,
  6,
  -0.001708984375,
  0.999987618596,
  -0.001708984375,
  0.999716507371),
 (0.25,
  7,
  0.000366210938,
  1.000002653191,
  0.000366210938,
  1.000060765647),
 (0.25,
  8,
  -4.5776367e-05,
  0.999999668352,
  -4.5776367e-05,
  0.999992404756),
 (0.25,
  9,
  2.2888184e-05,
  1.000000165824,
  2.2888184e-05,
  1.000003797651),
 (0.25, 10, 0.0, 1.0, 0.0, 1.0),
 (0.5,
  2,
  -8.0,
  0.945762711864,
  -8.0,
  0.483870967742),
 (0.5,
  3,
  2.375,
  1.017025089606,
  2.375,
  1.316666666667),
 (0.5,
  4,
  -0.5,
  0.996475770925,
  -0.5,
  0.949367088608),
 (0.5,
  5,
  0.40625,
  1.002873563218,
  0.40625,
  1.043333333333),
 (0.5,
  6,
  -0.109375,
  0.999228565131,
  -0.109375,
  0.988817891374),
 (0.5,
  7,
  0.046875,
  1.000330870189,
  0.046875,
  1.004846526656),
 (0.5,
  8,
  -0.01171875,
  0.999917309813,
  -0.01171875,
  0.998794212219),
 (0.5,
  9,
  0.01171875,
  1.000082697026,
  0.01171875,
  1.001207243461),
 (0.5, 10, 0.0, 1.0, 0.0, 1.0),
 (1.0,
  2,
  -32.0,
  0.803680981595,
  -32.0,
  -0.032258064516),
 (1.0, 3, 19.0, 1.145038167939, 19.0, 0.0),
 (1.0,
  4,
  -8.0,
  0.946666666667,
  -8.0,
  0.555555555556),
 (1.0, 5, 13.0, 1.091549295775, 13.0, 2.3),
 (1.0,
  6,
  -7.0,
  0.954838709677,
  -7.0,
  0.695652173913),
 (1.0, 7, 6.0, 1.040540540541, 6.0, 1.375),
 (1.0,
  8,
  -3.0,
  0.980519480519,
  -3.0,
  0.863636363636),
 (1.0,
  9,
  6.0,
  1.039735099338,
  6.0,
  1.315789473684),
 (1.0, 10, 0.0, 1.0, 0.0, 1.0),
 (2.0,
  2,
  -128.0,
  0.340206185567,
  -128.0,
  -1.064516129032),
 (2.0, 3, 152.0, 3.30303030303, 152.0, 0.0),
 (2.0,
  4,
  -128.0,
  0.412844036697,
  -128.0,
  -0.488372093023),
 (2.0, 5, 416.0, 5.622222222222, 416.0, 0.0),
 (2.0,
  6,
  -448.0,
  0.114624505929,
  -448.0,
  -0.197860962567),
 (2.0, 7, 768.0, 14.241379310345, 768.0, 0.0),
 (2.0,
  8,
  -768.0,
  0.070217917676,
  -768.0,
  -0.106628242075),
 (2.0, 9, 3072.0, 53.965517241379, 3072.0, 0.0),
 (2.0, 10, 0.0, 1.0, 0.0, 1.0),
 (4.0, 2, -512.0, -1.0, -512.0, -3.129032258065),
 (4.0, 3, 1216.0, 0.0, 1216.0, 0.0),
 (4.0,
  4,
  -2048.0,
  -1.133333333333,
  -2048.0,
  -1.473429951691),
 (4.0, 5, 13312.0, 0.0, 13312.0, 0.0),
 (4.0,
  6,
  -28672.0,
  -1.34554973822,
  -28672.0,
  -1.371154482302),
 (4.0, 7, 98304.0, 0.0, 98304.0, 0.0),
 (4.0,
  8,
  -196608.0,
  -1.401876465989,
  -196608.0,
  -1.405755959082),
 (4.0, 9, 1572864.0, 0.0, 1572864.0, 0.0),
 (4.0, 10, 0.0, 1.0, 0.0, 1.0)]
EXPECTED_DAMPED = [(0.5,
  19.4375,
  151.4375,
  -5.5625,
  0.964570063694),
 (0.75,
  18.032745361328,
  150.032745361328,
  -6.967254638672,
  0.955622581919),
 (0.9,
  20.49042856,
  152.49042856,
  -4.50957144,
  0.971276615032)]
EXPECTED_SENSITIVITY = [('v1+1',
  26.0,
  158.0,
  1.0,
  1.04,
  1.0,
  1.006369426752),
 ('v1-1',
  24.0,
  156.0,
  -1.0,
  0.96,
  -1.0,
  0.993630573248),
 ('v2+1',
  24.0,
  156.0,
  -1.0,
  0.96,
  -1.0,
  0.993630573248),
 ('v2-1',
  26.0,
  158.0,
  1.0,
  1.04,
  1.0,
  1.006369426752),
 ('v3+1',
  26.0,
  158.0,
  1.0,
  1.04,
  1.0,
  1.006369426752),
 ('v3-1',
  24.0,
  156.0,
  -1.0,
  0.96,
  -1.0,
  0.993630573248)]
EXPECTED_PRIMARY = 157.0
EXPECTED_COMPARATORS = (147.015625,
 146.090909090909,
 151.181910819505,
 155.809547908232,
 171.276839348301,
 157.0,
 107.73862483653,
 162.942804428044,
 162.005425923021,
 148.900186709126,
 140.00782778865,
 20.809287482061,
 5.669885490556,
 0.243542435424)
EXPECTED_COMPARATOR_PAIRWISE = [('chao1', -9.984375, 0.936405254777),
 ('chao1_bc', -10.909090909091, 0.930515344528),
 ('zelterman', -5.818089180495, 0.962942107131),
 ('chao_bunge10', -1.190452091768, 0.9924175026),
 ('chao_lee', 14.276839348301, 1.090935282473),
 ('efron_thisted10', 0.0, 1.0),
 ('chao_shen_eff',
  -49.26137516347,
  0.686233279214),
 ('jackknife1', 5.942804428044, 1.037852257503),
 ('jackknife2', 5.005425923021, 1.031881693777),
 ('bootstrap', -8.099813290874, 0.948408832542),
 ('good_turing_v_over_c',
  -16.99217221135,
  0.891769603749),
 ('margalef', -136.190712517939, 0.13254323237),
 ('menhinick', -151.330114509444, 0.036113920322),
 ('ttr', -156.756457564576, 0.001551225703)]
EXPECTED_SHARES = (0.234848484848,
 0.242424242424,
 0.765151515152,
 0.057195571956,
 0.118081180812)
EXPECTED_SPECTRUM = [(1,
  31,
  0.234848484848,
  0.057195571956,
  0.234848484848,
  0.057195571956,
  31.0,
  31.0),
 (2,
  32,
  0.242424242424,
  0.118081180812,
  0.477272727273,
  0.175276752768,
  -32.0,
  -1.0),
 (3,
  19,
  0.143939393939,
  0.105166051661,
  0.621212121212,
  0.280442804428,
  19.0,
  18.0),
 (4,
  8,
  0.060606060606,
  0.059040590406,
  0.681818181818,
  0.339483394834,
  -8.0,
  10.0),
 (5,
  13,
  0.098484848485,
  0.119926199262,
  0.780303030303,
  0.459409594096,
  13.0,
  23.0),
 (6,
  7,
  0.05303030303,
  0.077490774908,
  0.833333333333,
  0.536900369004,
  -7.0,
  16.0),
 (7,
  6,
  0.045454545455,
  0.077490774908,
  0.878787878788,
  0.614391143911,
  6.0,
  22.0),
 (8,
  3,
  0.022727272727,
  0.044280442804,
  0.901515151515,
  0.658671586716,
  -3.0,
  19.0),
 (9,
  6,
  0.045454545455,
  0.09963099631,
  0.94696969697,
  0.758302583026,
  6.0,
  25.0),
 (10,
  0,
  0.0,
  0.0,
  0.94696969697,
  0.758302583026,
  0.0,
  25.0),
 ('gt10',
  7,
  0.05303030303,
  0.241697416974,
  1.0,
  1.0,
  3.0,
  28.0)]
EXPECTED_ELIGIBLE = (69,
 (-1.376811594203, -2.0, -2.0, 0.0),
 (0.9912304994,
  0.987261146497,
  0.987261146497,
  1.0),
 (-0.768115942029, -2.0, -2.0, 2.0),
 [(44,
   ['ParseError',
    'Path',
    'Report',
    'add_argument',
    'all',
    'args',
    'book',
    'book_seeds',
    'caps',
    'close',
    'default',
    'defaults',
    'dict',
    'doc',
    'doc_seeds',
    'efforts',
    'elem',
    'exc',
    'get',
    'help',
    'high',
    'low',
    'match',
    'object',
    'overrides',
    'parser',
    'path',
    'print',
    're',
    'readme',
    'root',
    'run_sh',
    'runbook',
    'sdf',
    'sdf_seeds',
    'search_one',
    'sorted',
    'suction',
    'tag',
    'track_bounds',
    'type',
    'value',
    'values',
    'world']),
  (7,
   ['add',
    'float',
    'group',
    'int',
    'report',
    'str',
    'text']),
  (0, []),
  (18,
   ['TOL',
    'belt_default',
    'bounds',
    'c',
    'check',
    'checks',
    'failed',
    'failures',
    'floats',
    'json',
    'list',
    'plugin',
    'read_text',
    'seed_default',
    'seeds_match',
    'self',
    'torque',
    'warnings']),
  (0, []),
  (0, [])],
 [('report', 27, -1.0, 0.0),
  ('float', 22, -1.0, 0.0),
  ('str', 21, -1.0, 0.0),
  ('text', 19, -1.0, 0.0),
  ('add', 17, -1.0, 0.0),
  ('int', 14, -1.0, 0.0),
  ('group', 11, -1.0, -1.0),
  ('ParseError', 9, -2.0, -2.0),
  ('Path', 9, -2.0, -2.0),
  ('args', 9, -2.0, -2.0)],
 [('Report', 3, -2.0, -2.0),
  ('all', 3, -2.0, -2.0),
  ('book_seeds', 3, -2.0, -2.0),
  ('defaults', 3, -2.0, -2.0),
  ('help', 3, -2.0, -2.0),
  ('high', 3, -2.0, -2.0),
  ('low', 3, -2.0, -2.0),
  ('match', 3, -2.0, -2.0),
  ('object', 3, -2.0, -2.0),
  ('path', 3, -2.0, -2.0)],
 [('ParseError',
   9,
   0.016605166052,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('Path',
   9,
   0.016605166052,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('Report',
   3,
   0.005535055351,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('TOL',
   4,
   0.007380073801,
   159.0,
   2.0,
   1.012738853503,
   157.0,
   0.0,
   1.0),
  ('add',
   17,
   0.031365313653,
   157.0,
   0.0,
   1.0,
   156.0,
   -1.0,
   0.993630573248),
  ('add_argument',
   7,
   0.012915129151,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('all',
   3,
   0.005535055351,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('args',
   9,
   0.016605166052,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('belt_default',
   8,
   0.014760147601,
   159.0,
   2.0,
   1.012738853503,
   157.0,
   0.0,
   1.0),
  ('book',
   7,
   0.012915129151,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('book_seeds',
   3,
   0.005535055351,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('bounds',
   6,
   0.011070110701,
   159.0,
   2.0,
   1.012738853503,
   157.0,
   0.0,
   1.0),
  ('c',
   6,
   0.011070110701,
   159.0,
   2.0,
   1.012738853503,
   157.0,
   0.0,
   1.0),
  ('caps',
   5,
   0.009225092251,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('check',
   4,
   0.007380073801,
   159.0,
   2.0,
   1.012738853503,
   157.0,
   0.0,
   1.0),
  ('checks',
   6,
   0.011070110701,
   159.0,
   2.0,
   1.012738853503,
   157.0,
   0.0,
   1.0),
  ('close',
   5,
   0.009225092251,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('default',
   5,
   0.009225092251,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('defaults',
   3,
   0.005535055351,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('dict',
   5,
   0.009225092251,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('doc',
   7,
   0.012915129151,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('doc_seeds',
   5,
   0.009225092251,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('efforts',
   5,
   0.009225092251,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('elem',
   5,
   0.009225092251,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('exc',
   7,
   0.012915129151,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('failed',
   4,
   0.007380073801,
   159.0,
   2.0,
   1.012738853503,
   157.0,
   0.0,
   1.0),
  ('failures',
   4,
   0.007380073801,
   159.0,
   2.0,
   1.012738853503,
   157.0,
   0.0,
   1.0),
  ('float',
   22,
   0.040590405904,
   157.0,
   0.0,
   1.0,
   156.0,
   -1.0,
   0.993630573248),
  ('floats',
   4,
   0.007380073801,
   159.0,
   2.0,
   1.012738853503,
   157.0,
   0.0,
   1.0),
  ('get',
   5,
   0.009225092251,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('group',
   11,
   0.020295202952,
   156.0,
   -1.0,
   0.993630573248,
   156.0,
   -1.0,
   0.993630573248),
  ('help',
   3,
   0.005535055351,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('high',
   3,
   0.005535055351,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('int',
   14,
   0.025830258303,
   157.0,
   0.0,
   1.0,
   156.0,
   -1.0,
   0.993630573248),
  ('json',
   4,
   0.007380073801,
   159.0,
   2.0,
   1.012738853503,
   157.0,
   0.0,
   1.0),
  ('list',
   8,
   0.014760147601,
   159.0,
   2.0,
   1.012738853503,
   157.0,
   0.0,
   1.0),
  ('low',
   3,
   0.005535055351,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('match',
   3,
   0.005535055351,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('object',
   3,
   0.005535055351,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('overrides',
   7,
   0.012915129151,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('parser',
   9,
   0.016605166052,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('path',
   3,
   0.005535055351,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('plugin',
   4,
   0.007380073801,
   159.0,
   2.0,
   1.012738853503,
   157.0,
   0.0,
   1.0),
  ('print',
   5,
   0.009225092251,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('re',
   3,
   0.005535055351,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('read_text',
   6,
   0.011070110701,
   159.0,
   2.0,
   1.012738853503,
   157.0,
   0.0,
   1.0),
  ('readme',
   3,
   0.005535055351,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('report',
   27,
   0.049815498155,
   157.0,
   0.0,
   1.0,
   156.0,
   -1.0,
   0.993630573248),
  ('root',
   9,
   0.016605166052,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('run_sh',
   3,
   0.005535055351,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('runbook',
   3,
   0.005535055351,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('sdf',
   5,
   0.009225092251,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('sdf_seeds',
   5,
   0.009225092251,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('search_one',
   9,
   0.016605166052,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('seed_default',
   8,
   0.014760147601,
   159.0,
   2.0,
   1.012738853503,
   157.0,
   0.0,
   1.0),
  ('seeds_match',
   6,
   0.011070110701,
   159.0,
   2.0,
   1.012738853503,
   157.0,
   0.0,
   1.0),
  ('self',
   6,
   0.011070110701,
   159.0,
   2.0,
   1.012738853503,
   157.0,
   0.0,
   1.0),
  ('sorted',
   3,
   0.005535055351,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('str',
   21,
   0.038745387454,
   157.0,
   0.0,
   1.0,
   156.0,
   -1.0,
   0.993630573248),
  ('suction',
   7,
   0.012915129151,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('tag',
   5,
   0.009225092251,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('text',
   19,
   0.035055350554,
   157.0,
   0.0,
   1.0,
   156.0,
   -1.0,
   0.993630573248),
  ('torque',
   6,
   0.011070110701,
   159.0,
   2.0,
   1.012738853503,
   157.0,
   0.0,
   1.0),
  ('track_bounds',
   3,
   0.005535055351,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('type',
   5,
   0.009225092251,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('value',
   3,
   0.005535055351,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('values',
   3,
   0.005535055351,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497),
  ('warnings',
   4,
   0.007380073801,
   159.0,
   2.0,
   1.012738853503,
   157.0,
   0.0,
   1.0),
  ('world',
   3,
   0.005535055351,
   155.0,
   -2.0,
   0.987261146497,
   155.0,
   -2.0,
   0.987261146497)])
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
EXPECTED_FIRST = 'TOL'
EXPECTED_LAST = 'main'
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
            r"config_check identifier-good-toulmin",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(
        r"identifier-good-toulmin", t,
        flags=re.IGNORECASE)) for t in doc_texts())


def test_config_check_identifier_good_toulmin_total():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_config_check_identifier_good_toulmin_maximum():
    ids = identifier_stream()
    assert max(frequencies(ids).values()) == (
        EXPECTED_MAX_FREQUENCY)
    assert at_frequency(ids, EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED


def test_config_check_identifier_good_toulmin_minimum():
    ids = identifier_stream()
    assert min(frequencies(ids).values()) == (
        EXPECTED_MIN_FREQUENCY)
    assert at_frequency(ids, EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED


def test_config_check_identifier_good_toulmin_grid():
    profile = gt_profile(identifier_stream())
    assert profile["grid"] == EXPECTED_GRID
    assert len(EXPECTED_GRID) == 50
    assert profile["primary"] == EXPECTED_PRIMARY
    row = [r for r in EXPECTED_GRID
           if r[0] == 1.0 and r[1] == 10][0]
    assert row[3] == EXPECTED_PRIMARY
    assert abs(row[2] - (row[3] - EXPECTED_DISTINCT)) \
        < 1e-9


def test_config_check_identifier_good_toulmin_pairwise():
    profile = gt_profile(identifier_stream())
    assert profile["pairwise_t"] == EXPECTED_PAIRWISE_T
    assert len(EXPECTED_PAIRWISE_T) == 10
    assert profile["successive_k"] == \
        EXPECTED_SUCCESSIVE_K
    assert len(EXPECTED_SUCCESSIVE_K) == 45


def test_config_check_identifier_good_toulmin_damped():
    profile = gt_profile(identifier_stream())
    assert profile["damped"] == EXPECTED_DAMPED
    assert [r[0] for r in EXPECTED_DAMPED] == \
        [0.5, 0.75, 0.9]
    assert profile["sensitivity"] == \
        EXPECTED_SENSITIVITY
    assert [r[0] for r in EXPECTED_SENSITIVITY] == [
        "v1+1", "v1-1", "v2+1", "v2-1", "v3+1", "v3-1"]


def test_config_check_identifier_good_toulmin_comparators():
    profile = gt_profile(identifier_stream())
    assert profile["comparators"] == EXPECTED_COMPARATORS
    assert len(EXPECTED_COMPARATORS) == 14
    assert profile["comparator_pairwise"] == \
        EXPECTED_COMPARATOR_PAIRWISE
    assert profile["shares"] == EXPECTED_SHARES
    assert EXPECTED_COMPARATORS[5] == EXPECTED_PRIMARY


def test_config_check_identifier_good_toulmin_spectrum():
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


def test_config_check_identifier_good_toulmin_eligible():
    profile = gt_profile(identifier_stream())
    assert profile["eligible"] == EXPECTED_ELIGIBLE


def test_config_check_identifier_good_toulmin_eligible_ids():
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


def test_config_check_identifier_good_toulmin_eligible_order():
    top_f = [e[1] for e in EXPECTED_ELIGIBLE[5]]
    bottom_f = [e[1] for e in EXPECTED_ELIGIBLE[6]]
    assert top_f == sorted(top_f, reverse=True)
    assert bottom_f == sorted(bottom_f)
    for stats in EXPECTED_ELIGIBLE[1:4]:
        assert stats[2] <= stats[1] <= stats[3]
        assert stats[2] <= stats[0] <= stats[3]


def test_config_check_identifier_good_toulmin_summary():
    profile = gt_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert abs(EXPECTED_SUMMARY[0]
               - EXPECTED_DISTINCT / EXPECTED_TOTAL) < 1e-9
    assert abs(EXPECTED_SUMMARY[1]
               - EXPECTED_TOTAL / EXPECTED_DISTINCT) < 1e-9


def test_config_check_identifier_good_toulmin_bands():
    profile = gt_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v)
              for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_config_check_identifier_good_toulmin_top_shares():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_config_check_identifier_good_toulmin_top10():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    assert [(i + 1, ident, f) for i, (ident, f)
            in enumerate(ranked[:10])] == EXPECTED_TOP10


def test_config_check_identifier_good_toulmin_bottom10():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    assert [(i + 1, ident, f) for i, (ident, f)
            in enumerate(ranked[:10])] == EXPECTED_BOTTOM10


def test_config_check_identifier_good_toulmin_distribution():
    freq = frequencies(identifier_stream())
    dist = dict(sorted(Counter(freq.values()).items()))
    assert dist == EXPECTED_FOF
    assert sum(dist.values()) == EXPECTED_DISTINCT
    assert sum(f * c for f, c in dist.items()) == \
        EXPECTED_TOTAL


def test_config_check_identifier_good_toulmin_probes():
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


def test_config_check_identifier_good_toulmin_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
