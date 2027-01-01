"""Static parity contract (#6074): scripts/closure_report.py
identifier-nsb Bayesian Dirichlet-mixture
entropy-estimator profile vs documented
identifier-nsb anchors.

Identifiers: ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name,
ast.Attribute.attr, ast.keyword.arg non-None; every
occurrence ordered by (lineno, col_offset) of owning
node, collection order tie-break; distinct
case-sensitively exactly as written. N total, V
distinct, f_i frequency, p_i=f_i/N, V_k=#{f_i=k},
mu=N/V (0.0 if V==0), median type-7 Q(0.5),
population std.

Plugin tuple: H=-sum p_i ln p_i (nats), bits
H/ln2, log10 H/ln10, effective exp(H), evenness
H/ln V, redundancy 1-evenness, gap ln V-H.

NSB-style profile: digamma psi via recurrence to
x>=10 plus asymptotic psi(x)=ln x-1/(2x)
-1/(12x^2)+1/(120x^4)-1/(252x^6). For symmetric
Dirichlet concentration a>0 per type: A=N+V*a,
q_i(a)=(f_i+a)/A, posterior expected entropy
E_a[H]=psi(A+1)-sum ((f_i+a)/A)*psi(f_i+a+1),
Hq(a)=-sum q_i(a) ln q_i(a), Jensen gap
Hq(a)-E_a[H]. Alpha grid a_j=10^(-3+0.25j),
j=0..16, log-uniform prior; log posterior weight
L_j=lgamma(V*a_j)-lgamma(N+V*a_j)
+sum_i[lgamma(f_i+a_j)-lgamma(a_j)] (common
multinomial coefficient omitted), w=softmax(L).
Grid rows: (j,a_j,L_j-L_max,w_j,cumulative w,
E_a[H],Hq(a),Jensen gap). Primary
H_nsb=sum_j w_j*E_{a_j}[H]. NSB tuple: H_nsb,
bits, log10, exp(H_nsb), evenness H_nsb/ln V,
redundancy, gap ln V-H_nsb, correction H_nsb-H,
correction/H, correction/(ln V-H), H_nsb/H,
posterior alpha mean, geometric mean
exp(sum w_j ln a_j), grid median (smallest a_j
with cumulative w>=0.5), MAP a_j (max w, smallest
a on tie), MAP weight, MAP E, MAP Hq, MAP Jensen
gap, weight entropy -sum w_j ln w_j, effective
grid count exp(weight entropy), posterior sd of
E_a[H] under w, H_nsb-0.5sd, H_nsb+0.5sd,
H_nsb-sd, H_nsb+sd, H_nsb-2sd, H_nsb+2sd.

Variant rows (label,value,value-H_nsb,
value/H_nsb): fixed a in 0.01/0.05/0.1/0.25/0.5/
1/2/5/10 E_a[H] (fixed_e_*) and Hq(a)
(fixed_hq_*); grid step 0.5 (j even only,
renormalized); grid truncated a<=1, a>=0.01
(renormalized); uniform-in-a prior weights
proportional a_j; prior weights proportional
sqrt(a_j); N halved/doubled in A and L_j only
(f_i,V fixed, E with A'=N'+V*a, numerators
f_i+a); V+1 and max(V-1,1) in A/L_j/grid
formulas only (f_i list fixed). Sensitivity
rows same shape: H_nsb with V_1+1 and
max(V_1-1,0) via adding/removing one hapax type
(N,V,spectrum rebuilt; unchanged if no hapax to
remove).

Entropy comparators (label,value,value-H_nsb,
value/H_nsb,value-H,value/H,(value-H_nsb)/sd_b,
(value-H)/sd_b): Miller-Madow H+(V-1)/(2N);
Panzeri-Treves H+(V-1)/(2N)+(S-1)/(12N^2),
S=sum N/f_i; Grassberger sum_i (f_i/N)[ln N
-psi(f_i)+(-1)^f_i I(f_i)], psi integer digamma,
I(k)=integral_0^1 (1-x^(k-1))/(1+x) dx;
Hausser-Strimmer H_hs=-sum p_i^s ln p_i^s,
p_i^s=lambda/V+(1-lambda)p_i,
lambda=clip((1-s2)/((N-1)(s2-1/V)),0,1),
s2=sum p_i^2; Chao-Shen H_cs=-sum p_hat
ln p_hat/(1-(1-p_hat)^N), p_hat=C f_i/N,
C=1-V_1/N; Basharin sd_b=sqrt(q/N+(V-1)/(2N^2)),
q=max(sum p_i (ln p_i)^2-H^2,0); jackknife
entropy N*H-(N-1)*mean leave-one-occurrence H
(weighted by f_i); Simpson sum p_i^2;
Gini-Simpson 1-sum p_i^2; Renyi-2 -ln sum p_i^2;
Berger-Parker max p_i. Richness comparators
(label,value,value-exp(H_nsb),value/exp(H_nsb)):
Chao1 classic V+V_1^2/(2V_2) if V_2>0 else
V+V_1(V_1-1)/2; Chao1 bias-corrected
V+V_1(V_1-1)/(2(V_2+1)); Zelterman
V/(1-exp(-2V_2/V_1)) fallback V; Chao-Bunge
S_cb(10): theta=1-V_1*Q_rare/n_rare^2,
n_rare=sum_{k<=10} kV_k, Q_rare=sum k^2 V_k,
S=#{f>10}+#{2<=f<=10}/theta fallback V if
theta<=0; Chao-Lee S_cl=V/C+(V_1/C)*gamma2,
gamma2=max((V/C)*sum f(f-1)/(N(N-1))-1,0),
fallback V if C<=0; Efron-Thisted S_10(1.0) and
Good-Toulmin S_10(1.0), both
V+sum_{k=1..10} (-1)^(k+1) V_k; jackknife-1
V+V_1(N-1)/N; jackknife-2
V+V_1(2N-3)/N-V_2(N-2)^2/(N(N-1)) (0.0 if N<2);
bootstrap V+sum (1-p_i)^N; Good-Turing V/C
(C=1-V_1/N, fallback V if C<=0); Margalef
(V-1)/ln N (0.0 if N<=1); Menhinick V/sqrt(N);
TTR V/N. Shares: V_1/V,V_2/V,(V-V_1)/V,V_1/N,
2V_2/N.

Spectrum k=1..10 plus gt10 rows: (k,V_k,type
share V_k/V,token share kV_k/N,cumulative type,
cumulative token,plugin entropy term group share
V_k*(k/N)*(-ln(k/N))/H,cumulative group share,
per-type term share (k/N)*(-ln(k/N))/H,
posterior-mean mass share at MAP alpha
V_k*q_MAP(k), q_MAP(k)=(k+a_MAP)/(N+V*a_MAP),
expected-entropy contribution share at MAP alpha
V_k*((k+a_MAP)/A_MAP)*(psi(A_MAP+1)
-psi(k+a_MAP+1))/E_MAP[H],cumulative expected
share); gt10 aggregates f_i>10 exactly (group
shares summed over those types, per-type share
0.0, cumulative then full totals; 0.0 if empty).

Eligible f_i>=3 (sorted; all zero/empty if
none): ident,f_i,p_i,plugin entropy term
-p_i ln p_i,term share of H,q_i at MAP alpha,
leave-one-occurrence-out H_nsb,delta,ratio,
MAP alpha,delta,ratio,leave-one-type-out H_nsb,
delta,ratio,MAP alpha,delta,ratio (N,V,spectrum
rebuilt each time; delta=recomputed-primary).
Aggregates: count, mean/median/min/max of
leave-one-type H_nsb delta, leave-one-occurrence
H_nsb delta; bands by leave-one-type delta
(-inf,-0.001),[-0.001,-0.0001),[-0.0001,0),
[0,0.0001),[0.0001,0.001),[0.001,inf) counts+
sorted lists; top-10 eligible by f_i desc ident
asc, bottom-10 by f_i asc ident asc, each ident,
f_i,leave-one-type delta,leave-one-occurrence
delta.

Also TTR/mu/median/pop-std summary, mean bands
(f_i>mu,f_i==mu,f_i<mu counts+sorted lists),
top-1/5/10 shares, top/bottom-10,
frequency-of-frequencies, first/last, SHA-256 of
ordered stream, documented ``identifier-nsb``
anchors in repo Markdown (exact; none invented).
Floats 12dp; 0.0 on zero/non-positive denominator
unless stated. Stdlib only; target parsed as
text, never imported/executed.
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
EXPECTED_PLUGIN = (4.224324630117,
 6.094412194975,
 1.834600876628,
 68.328341058215,
 0.913372856589,
 0.086627143411,
 0.400648183167)
EXPECTED_GRID = [(0,
  0.001,
  -555.314045312301,
  0.0,
  0.0,
  4.091114215181,
  4.224550822525,
  0.133436607344),
 (1,
  0.00177827941,
  -497.577683873435,
  0.0,
  0.0,
  4.091313981984,
  4.224726718468,
  0.133412736483),
 (2,
  0.00316227766,
  -440.13611331136,
  0.0,
  0.0,
  4.09166890267,
  4.225039197627,
  0.133370294957),
 (3,
  0.005623413252,
  -383.185998197202,
  0.0,
  0.0,
  4.092299039166,
  4.225593885241,
  0.133294846076),
 (4,
  0.01,
  -327.032689227682,
  0.0,
  0.0,
  4.093416409359,
  4.226577163219,
  0.13316075386),
 (5,
  0.0177827941,
  -272.132192508403,
  0.0,
  0.0,
  4.09539338165,
  4.228315931275,
  0.132922549624),
 (6,
  0.031622776602,
  -219.140411016448,
  0.0,
  0.0,
  4.098877619758,
  4.231377395042,
  0.132499775284),
 (7,
  0.056234132519,
  -168.962224535236,
  0.0,
  0.0,
  4.104976172573,
  4.236726893688,
  0.131750721115),
 (8,
  0.1,
  -122.778888282261,
  0.0,
  0.0,
  4.115522921103,
  4.24595116725,
  0.130428246147),
 (9,
  0.177827941004,
  -82.017315330869,
  0.0,
  0.0,
  4.133386902418,
  4.261497482114,
  0.128110579696),
 (10,
  0.316227766017,
  -48.221735253033,
  0.0,
  0.0,
  4.162598164822,
  4.286710096953,
  0.124111932131),
 (11,
  0.56234132519,
  -22.809365309425,
  9.9e-11,
  9.9e-11,
  4.207690682593,
  4.325121455426,
  0.117430772833),
 (12,
  1.0,
  -6.722459811533,
  0.00096046909,
  0.000960469189,
  4.27134129569,
  4.378260782022,
  0.106919486332),
 (13,
  1.778279410039,
  0.0,
  0.798014153302,
  0.798974622491,
  4.350329888425,
  4.44227084335,
  0.091940954924),
 (14,
  3.162277660168,
  -1.379687418625,
  0.200826010669,
  0.99980063316,
  4.433242651408,
  4.506609815832,
  0.073367164425),
 (15,
  5.623413251903,
  -8.29482670462,
  0.000199348571,
  0.999999981732,
  4.50510111806,
  4.558950521159,
  0.053849403099),
 (16,
  10.0,
  -17.592478543616,
  1.8268e-08,
  1.0,
  4.556661105389,
  4.593169922271,
  0.036508816882)]
EXPECTED_NSB = (4.366935918926,
 6.300156794114,
 1.896536172414,
 78.80180627917,
 0.9442079111,
 0.0557920889,
 0.258036894359,
 0.142611288809,
 0.03375954769,
 0.355951417728,
 1.03375954769,
 2.056241416082,
 1.995565896212,
 1.778279410039,
 1.778279410039,
 0.798014153302,
 4.350329888425,
 4.44227084335,
 0.091940954924,
 0.51081666633,
 1.666651737674,
 0.03340047896,
 4.350235679445,
 4.383636158406,
 4.333535439965,
 4.400336397886,
 4.300134961005,
 4.433736876847)
EXPECTED_PRIMARY = 4.366935918926
EXPECTED_VARIANTS = [('fixed_e_0.01',
  4.093416409359,
  -0.273519509566,
  0.93736580645),
 ('fixed_hq_0.01',
  4.226577163219,
  -0.140358755706,
  0.967858755358),
 ('fixed_e_0.05',
  4.103443031199,
  -0.263492887727,
  0.939661837815),
 ('fixed_hq_0.05',
  4.235383143007,
  -0.131552775919,
  0.969875267611),
 ('fixed_e_0.1',
  4.115522921103,
  -0.251412997823,
  0.942428054249),
 ('fixed_hq_0.1',
  4.24595116725,
  -0.120984751676,
  0.972295276615),
 ('fixed_e_0.25',
  4.149005643898,
  -0.217930275028,
  0.950095380589),
 ('fixed_hq_0.25',
  4.275010365693,
  -0.091925553233,
  0.97894964457),
 ('fixed_e_0.5',
  4.197008422264,
  -0.169927496661,
  0.961087705472),
 ('fixed_hq_0.5',
  4.316078099776,
  -0.05085781915,
  0.988353889296),
 ('fixed_e_1',
  4.27134129569,
  -0.095594623236,
  0.978109451338),
 ('fixed_hq_1',
  4.378260782022,
  0.011324863096,
  1.002593320192),
 ('fixed_e_2',
  4.367429878684,
  0.000493959758,
  1.000113113581),
 ('fixed_hq_2',
  4.455807427961,
  0.088871509036,
  1.020350999118),
 ('fixed_e_5',
  4.491926828387,
  0.124990909462,
  1.028622107533),
 ('fixed_hq_5',
  4.549675383591,
  0.182739464665,
  1.041846152098),
 ('fixed_e_10',
  4.556661105389,
  0.189725186463,
  1.043445837078),
 ('fixed_hq_10',
  4.593169922271,
  0.226234003345,
  1.051806119335),
 ('grid_step_0.5',
  4.432472039921,
  0.065536120995,
  1.015007346618),
 ('grid_trunc_a_le_1',
  4.271341289123,
  -0.095594629803,
  0.978109449835),
 ('grid_trunc_a_ge_0.01',
  4.366935918926,
  0.0,
  1.0),
 ('prior_uniform_a',
  4.37598489309,
  0.009048974164,
  1.002072156389),
 ('prior_sqrt_a',
  4.371140283889,
  0.004204364963,
  1.000962772306),
 ('n_half',
  4.036453469408,
  -0.330482449517,
  0.924321662682),
 ('n_double',
  5.653041980631,
  1.286106061705,
  1.294509946009),
 ('v_plus1',
  4.372633648131,
  0.005697729205,
  1.001304743031),
 ('v_minus1',
  4.361896161882,
  -0.005039757043,
  0.998845928327)]
EXPECTED_SENSITIVITY = [('hapax_plus1',
  4.375221254081,
  0.008285335155,
  1.001897288009),
 ('hapax_minus1',
  4.358637492329,
  -0.008298426597,
  0.998099714136)]
EXPECTED_ENTROPY_COMP = [('miller_madow',
  4.370701441711,
  0.003765522785,
  1.000862280293,
  0.146376811594,
  1.034650938176,
  0.070440542802,
  2.738228567446),
 ('panzeri_treves',
  4.384311662327,
  0.017375743401,
  1.003978932534,
  0.15998703221,
  1.037872807187,
  0.325042993101,
  2.992831017745),
 ('grassberger',
  4.440848714239,
  0.073912795314,
  1.016925550703,
  0.216524084122,
  1.051256497329,
  1.382665228347,
  4.050453252991),
 ('hausser_strimmer',
  4.383433870537,
  0.016497951611,
  1.003777923908,
  0.15910924042,
  1.0376650126,
  0.308622396633,
  2.976410421277),
 ('chao_shen',
  4.443434099365,
  0.076498180439,
  1.017517587127,
  0.219109469248,
  1.051868520635,
  1.431029278168,
  4.098817302812),
 ('basharin_sd',
  0.053456754244,
  -4.313479164681,
  0.012241249983,
  -4.170867875873,
  0.012654509046,
  -80.69100389042,
  -78.023215865776),
 ('jackknife_entropy',
  4.434526827019,
  0.067590908093,
  1.015477879536,
  0.210202196902,
  1.049759953438,
  1.264403517369,
  3.932191542013),
 ('simpson',
  0.021802142407,
  -4.345133776519,
  0.004992549195,
  -4.20252248771,
  0.005161095398,
  -81.2831575347,
  -78.615369510056),
 ('gini_simpson',
  0.978197857593,
  -3.388738061333,
  0.224000964464,
  -3.246126772524,
  0.231563135707,
  -63.392140230912,
  -60.724352206268),
 ('renyi_2',
  3.825747038463,
  -0.541188880463,
  0.876071256709,
  -0.398577591654,
  0.90564702608,
  -10.123863450284,
  -7.45607542564),
 ('berger_parker',
  0.075362318841,
  -4.291573600085,
  0.017257482189,
  -4.148962311276,
  0.017840086982,
  -80.281222845794,
  -77.61343482115)]
EXPECTED_RICHNESS_COMP = [('chao1',
  128.630434782609,
  49.828628503439,
  1.632328506873),
 ('chao1_bc',
  126.791666666667,
  47.989860387497,
  1.608994420984),
 ('zelterman',
  139.4711885299,
  60.66938225073,
  1.76989837055),
 ('chao_bunge10',
  145.63350167246,
  66.83169539329,
  1.848098521454),
 ('chao_lee',
  158.392302712775,
  79.590496433605,
  2.010008528886),
 ('efron_thisted10',
  127.0,
  48.19819372083,
  1.61163818441),
 ('good_toulmin10',
  127.0,
  48.19819372083,
  1.61163818441),
 ('jackknife1',
  136.898550724638,
  58.096744445468,
  1.73725143101),
 ('jackknife2',
  148.895458375463,
  70.093652096294,
  1.889492962229),
 ('bootstrap',
  118.865007843543,
  40.063201564374,
  1.508404609692),
 ('good_turing_v_over_c',
  113.516129032258,
  34.714322753088,
  1.440526992873),
 ('margalef',
  17.284030511624,
  -61.517775767546,
  0.219335461048),
 ('menhinick',
  5.491495400993,
  -73.310310878176,
  0.069687430533),
 ('ttr',
  0.295652173913,
  -78.506154105257,
  0.00375184514)]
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
  0.140335650918,
  0.140335650918,
  0.004009590026,
  0.184731464137,
  0.215539626513,
  0.215539626513),
 (2,
  23,
  0.225490196078,
  0.133333333333,
  0.56862745098,
  0.234782608696,
  0.162563176758,
  0.302898827676,
  0.007067964207,
  0.165089257871,
  0.182577732769,
  0.398117359282),
 (3,
  15,
  0.147058823529,
  0.130434782609,
  0.71568627451,
  0.365217391304,
  0.14650961866,
  0.449408446336,
  0.009767307911,
  0.136163187128,
  0.144037051345,
  0.542154410627),
 (4,
  7,
  0.06862745098,
  0.08115942029,
  0.78431372549,
  0.446376811594,
  0.085634477058,
  0.535042923395,
  0.012233496723,
  0.076841084576,
  0.07822770857,
  0.620382119197),
 (5,
  6,
  0.058823529412,
  0.086956521739,
  0.843137254902,
  0.533333333333,
  0.087157878845,
  0.622200802239,
  0.014526313141,
  0.077262298707,
  0.076036374789,
  0.696418493986),
 (6,
  3,
  0.029411764706,
  0.052173913043,
  0.872549019608,
  0.585507246377,
  0.050042904854,
  0.672243707093,
  0.016680968285,
  0.044330405318,
  0.042316938608,
  0.738735432594),
 (7,
  5,
  0.049019607843,
  0.101449275362,
  0.921568627451,
  0.686956521739,
  0.093603642413,
  0.765847349506,
  0.018720728483,
  0.083382768803,
  0.077412104237,
  0.81614753683),
 (8,
  2,
  0.019607843137,
  0.046376811594,
  0.941176470588,
  0.733333333333,
  0.041324260126,
  0.807171609632,
  0.020662130063,
  0.037152611497,
  0.033618897346,
  0.849766434176),
 (9,
  0,
  0.0,
  0.0,
  0.941176470588,
  0.733333333333,
  0.0,
  0.807171609632,
  0.022517537228,
  0.0,
  0.0,
  0.849766434176),
 (10,
  1,
  0.009803921569,
  0.028985507246,
  0.950980392157,
  0.76231884058,
  0.024296547054,
  0.831468156686,
  0.024296547054,
  0.022375809725,
  0.01933366977,
  0.869100103946),
 ('gt10',
  5,
  0.049019607843,
  0.23768115942,
  1.0,
  1.0,
  0.168531843314,
  1.0,
  0.0,
  0.172671112239,
  0.130899896054,
  1.0)]
EXPECTED_ELIGIBLE = (44,
 (-0.0089412465,
  -0.013548763853,
  -0.014195085931,
  0.072355119158),
 (0.000103443972,
  -0.000231322892,
  -0.001778858222,
  0.00514460102),
 [(40,
   ['COLUMN',
    'ValueError',
    'abs',
    'add_argument',
    'args',
    'basename',
    'count',
    'dict',
    'digest',
    'digests',
    'fail_mm',
    'fieldnames',
    'float',
    'handle',
    'header',
    'high',
    'int',
    'len',
    'line',
    'list',
    'low',
    'match',
    'ordered',
    'os',
    'parser',
    'paths',
    'print',
    'rank',
    'raw',
    'reader',
    'seed_label',
    'seen',
    'self_test',
    'sorted',
    'summarize',
    'sys',
    't',
    'thresholds',
    'warn_mm',
    'worst']),
  (0, []),
  (0, []),
  (0, []),
  (0, []),
  (4, ['path', 'stats', 'str', 'values'])],
 [('path', 26, 0.072355119158, 0.00514460102),
  ('values', 18, 0.030319059848, 0.004217395948),
  ('stats', 15, 0.014859608341, 0.003725352348),
  ('str', 12, 0.001850616316, 0.003089573198),
  ('float', 11, -0.001752346545, 0.002830894748),
  ('print', 10, -0.004946855783, 0.002540271808),
  ('ordered', 8, -0.01003681518, 0.001829119204),
  ('os', 8, -0.01003681518, 0.001829119204),
  ('digest', 7, -0.011890853695, 0.001382560251),
  ('fail_mm',
   7,
   -0.011890853695,
   0.001382560251)],
 [('abs', 3, -0.013548763853, -0.001778858222),
  ('count', 3, -0.013548763853, -0.001778858222),
  ('dict', 3, -0.013548763853, -0.001778858222),
  ('digests',
   3,
   -0.013548763853,
   -0.001778858222),
  ('fieldnames',
   3,
   -0.013548763853,
   -0.001778858222),
  ('header', 3, -0.013548763853, -0.001778858222),
  ('high', 3, -0.013548763853, -0.001778858222),
  ('line', 3, -0.013548763853, -0.001778858222),
  ('match', 3, -0.013548763853, -0.001778858222),
  ('raw', 3, -0.013548763853, -0.001778858222)],
 [('COLUMN',
   6,
   0.017391304348,
   0.070465825179,
   0.016680968285,
   0.014776801773,
   4.367783507207,
   0.000847588282,
   1.000194092219,
   1.778279410039,
   0.0,
   1.0,
   4.353692692459,
   -0.013243226467,
   0.996967387039,
   1.778279410039,
   0.0,
   1.0),
  ('ValueError',
   4,
   0.011594202899,
   0.051678261518,
   0.012233496723,
   0.010977297797,
   4.366284308159,
   -0.000651610766,
   0.999850785361,
   1.778279410039,
   0.0,
   1.0,
   4.352740832995,
   -0.014195085931,
   0.996749417396,
   1.778279410039,
   0.0,
   1.0),
  ('abs',
   3,
   0.008695652174,
   0.041260279377,
   0.009767307911,
   0.009077545809,
   4.365157060704,
   -0.001778858222,
   0.999592653005,
   1.778279410039,
   0.0,
   1.0,
   4.353387155072,
   -0.013548763853,
   0.996897420959,
   1.778279410039,
   0.0,
   1.0),
  ('add_argument',
   4,
   0.011594202899,
   0.051678261518,
   0.012233496723,
   0.010977297797,
   4.366284308159,
   -0.000651610766,
   0.999850785361,
   1.778279410039,
   0.0,
   1.0,
   4.352740832995,
   -0.014195085931,
   0.996749417396,
   1.778279410039,
   0.0,
   1.0),
  ('args',
   5,
   0.014492753623,
   0.061363862385,
   0.014526313141,
   0.012877049785,
   4.367124883909,
   0.000188964983,
   1.000043271755,
   1.778279410039,
   0.0,
   1.0,
   4.352895017295,
   -0.01404090163,
   0.996784724601,
   1.778279410039,
   0.0,
   1.0),
  ('basename',
   5,
   0.014492753623,
   0.061363862385,
   0.014526313141,
   0.012877049785,
   4.367124883909,
   0.000188964983,
   1.000043271755,
   1.778279410039,
   0.0,
   1.0,
   4.352895017295,
   -0.01404090163,
   0.996784724601,
   1.778279410039,
   0.0,
   1.0),
  ('count',
   3,
   0.008695652174,
   0.041260279377,
   0.009767307911,
   0.009077545809,
   4.365157060704,
   -0.001778858222,
   0.999592653005,
   1.778279410039,
   0.0,
   1.0,
   4.353387155072,
   -0.013548763853,
   0.996897420959,
   1.778279410039,
   0.0,
   1.0),
  ('dict',
   3,
   0.008695652174,
   0.041260279377,
   0.009767307911,
   0.009077545809,
   4.365157060704,
   -0.001778858222,
   0.999592653005,
   1.778279410039,
   0.0,
   1.0,
   4.353387155072,
   -0.013548763853,
   0.996897420959,
   1.778279410039,
   0.0,
   1.0),
  ('digest',
   7,
   0.020289855072,
   0.079082434423,
   0.018720728483,
   0.016676553761,
   4.368318479177,
   0.001382560251,
   1.00031659733,
   1.778279410039,
   0.0,
   1.0,
   4.35504506523,
   -0.011890853695,
   0.997277071632,
   1.778279410039,
   0.0,
   1.0),
  ('digests',
   3,
   0.008695652174,
   0.041260279377,
   0.009767307911,
   0.009077545809,
   4.365157060704,
   -0.001778858222,
   0.999592653005,
   1.778279410039,
   0.0,
   1.0,
   4.353387155072,
   -0.013548763853,
   0.996897420959,
   1.778279410039,
   0.0,
   1.0),
  ('fail_mm',
   7,
   0.020289855072,
   0.079082434423,
   0.018720728483,
   0.016676553761,
   4.368318479177,
   0.001382560251,
   1.00031659733,
   1.778279410039,
   0.0,
   1.0,
   4.35504506523,
   -0.011890853695,
   0.997277071632,
   1.778279410039,
   0.0,
   1.0),
  ('fieldnames',
   3,
   0.008695652174,
   0.041260279377,
   0.009767307911,
   0.009077545809,
   4.365157060704,
   -0.001778858222,
   0.999592653005,
   1.778279410039,
   0.0,
   1.0,
   4.353387155072,
   -0.013548763853,
   0.996897420959,
   1.778279410039,
   0.0,
   1.0),
  ('float',
   11,
   0.031884057971,
   0.109861277063,
   0.026006826341,
   0.024275561713,
   4.369766813674,
   0.002830894748,
   1.000648256535,
   1.778279410039,
   0.0,
   1.0,
   4.365183572381,
   -0.001752346545,
   0.999598724008,
   1.778279410039,
   0.0,
   1.0),
  ('handle',
   4,
   0.011594202899,
   0.051678261518,
   0.012233496723,
   0.010977297797,
   4.366284308159,
   -0.000651610766,
   0.999850785361,
   1.778279410039,
   0.0,
   1.0,
   4.352740832995,
   -0.014195085931,
   0.996749417396,
   1.778279410039,
   0.0,
   1.0),
  ('header',
   3,
   0.008695652174,
   0.041260279377,
   0.009767307911,
   0.009077545809,
   4.365157060704,
   -0.001778858222,
   0.999592653005,
   1.778279410039,
   0.0,
   1.0,
   4.353387155072,
   -0.013548763853,
   0.996897420959,
   1.778279410039,
   0.0,
   1.0),
  ('high',
   3,
   0.008695652174,
   0.041260279377,
   0.009767307911,
   0.009077545809,
   4.365157060704,
   -0.001778858222,
   0.999592653005,
   1.778279410039,
   0.0,
   1.0,
   4.353387155072,
   -0.013548763853,
   0.996897420959,
   1.778279410039,
   0.0,
   1.0),
  ('int',
   4,
   0.011594202899,
   0.051678261518,
   0.012233496723,
   0.010977297797,
   4.366284308159,
   -0.000651610766,
   0.999850785361,
   1.778279410039,
   0.0,
   1.0,
   4.352740832995,
   -0.014195085931,
   0.996749417396,
   1.778279410039,
   0.0,
   1.0),
  ('len',
   4,
   0.011594202899,
   0.051678261518,
   0.012233496723,
   0.010977297797,
   4.366284308159,
   -0.000651610766,
   0.999850785361,
   1.778279410039,
   0.0,
   1.0,
   4.352740832995,
   -0.014195085931,
   0.996749417396,
   1.778279410039,
   0.0,
   1.0),
  ('line',
   3,
   0.008695652174,
   0.041260279377,
   0.009767307911,
   0.009077545809,
   4.365157060704,
   -0.001778858222,
   0.999592653005,
   1.778279410039,
   0.0,
   1.0,
   4.353387155072,
   -0.013548763853,
   0.996897420959,
   1.778279410039,
   0.0,
   1.0),
  ('list',
   7,
   0.020289855072,
   0.079082434423,
   0.018720728483,
   0.016676553761,
   4.368318479177,
   0.001382560251,
   1.00031659733,
   1.778279410039,
   0.0,
   1.0,
   4.35504506523,
   -0.011890853695,
   0.997277071632,
   1.778279410039,
   0.0,
   1.0),
  ('low',
   5,
   0.014492753623,
   0.061363862385,
   0.014526313141,
   0.012877049785,
   4.367124883909,
   0.000188964983,
   1.000043271755,
   1.778279410039,
   0.0,
   1.0,
   4.352895017295,
   -0.01404090163,
   0.996784724601,
   1.778279410039,
   0.0,
   1.0),
  ('match',
   3,
   0.008695652174,
   0.041260279377,
   0.009767307911,
   0.009077545809,
   4.365157060704,
   -0.001778858222,
   0.999592653005,
   1.778279410039,
   0.0,
   1.0,
   4.353387155072,
   -0.013548763853,
   0.996897420959,
   1.778279410039,
   0.0,
   1.0),
  ('ordered',
   8,
   0.023188405797,
   0.087283544936,
   0.020662130063,
   0.018576305749,
   4.36876503813,
   0.001829119204,
   1.000418856433,
   1.778279410039,
   0.0,
   1.0,
   4.356899103746,
   -0.01003681518,
   0.997701634426,
   1.778279410039,
   0.0,
   1.0),
  ('os',
   8,
   0.023188405797,
   0.087283544936,
   0.020662130063,
   0.018576305749,
   4.36876503813,
   0.001829119204,
   1.000418856433,
   1.778279410039,
   0.0,
   1.0,
   4.356899103746,
   -0.01003681518,
   0.997701634426,
   1.778279410039,
   0.0,
   1.0),
  ('parser',
   6,
   0.017391304348,
   0.070465825179,
   0.016680968285,
   0.014776801773,
   4.367783507207,
   0.000847588282,
   1.000194092219,
   1.778279410039,
   0.0,
   1.0,
   4.353692692459,
   -0.013243226467,
   0.996967387039,
   1.778279410039,
   0.0,
   1.0),
  ('path',
   26,
   0.075362318841,
   0.194845347404,
   0.046124615048,
   0.052771841533,
   4.372080519946,
   0.00514460102,
   1.001178080264,
   1.778279410039,
   0.0,
   1.0,
   4.439291038084,
   0.072355119158,
   1.016568852967,
   3.162277660168,
   1.383998250129,
   1.778279410039),
  ('paths',
   5,
   0.014492753623,
   0.061363862385,
   0.014526313141,
   0.012877049785,
   4.367124883909,
   0.000188964983,
   1.000043271755,
   1.778279410039,
   0.0,
   1.0,
   4.352895017295,
   -0.01404090163,
   0.996784724601,
   1.778279410039,
   0.0,
   1.0),
  ('print',
   10,
   0.028985507246,
   0.102636502146,
   0.024296547054,
   0.022375809725,
   4.369476190734,
   0.002540271808,
   1.000581705767,
   1.778279410039,
   0.0,
   1.0,
   4.361989063143,
   -0.004946855783,
   0.998867202113,
   1.778279410039,
   0.0,
   1.0),
  ('rank',
   5,
   0.014492753623,
   0.061363862385,
   0.014526313141,
   0.012877049785,
   4.367124883909,
   0.000188964983,
   1.000043271755,
   1.778279410039,
   0.0,
   1.0,
   4.352895017295,
   -0.01404090163,
   0.996784724601,
   1.778279410039,
   0.0,
   1.0),
  ('raw',
   3,
   0.008695652174,
   0.041260279377,
   0.009767307911,
   0.009077545809,
   4.365157060704,
   -0.001778858222,
   0.999592653005,
   1.778279410039,
   0.0,
   1.0,
   4.353387155072,
   -0.013548763853,
   0.996897420959,
   1.778279410039,
   0.0,
   1.0),
  ('reader',
   5,
   0.014492753623,
   0.061363862385,
   0.014526313141,
   0.012877049785,
   4.367124883909,
   0.000188964983,
   1.000043271755,
   1.778279410039,
   0.0,
   1.0,
   4.352895017295,
   -0.01404090163,
   0.996784724601,
   1.778279410039,
   0.0,
   1.0),
  ('seed_label',
   4,
   0.011594202899,
   0.051678261518,
   0.012233496723,
   0.010977297797,
   4.366284308159,
   -0.000651610766,
   0.999850785361,
   1.778279410039,
   0.0,
   1.0,
   4.352740832995,
   -0.014195085931,
   0.996749417396,
   1.778279410039,
   0.0,
   1.0),
  ('seen',
   4,
   0.011594202899,
   0.051678261518,
   0.012233496723,
   0.010977297797,
   4.366284308159,
   -0.000651610766,
   0.999850785361,
   1.778279410039,
   0.0,
   1.0,
   4.352740832995,
   -0.014195085931,
   0.996749417396,
   1.778279410039,
   0.0,
   1.0),
  ('self_test',
   3,
   0.008695652174,
   0.041260279377,
   0.009767307911,
   0.009077545809,
   4.365157060704,
   -0.001778858222,
   0.999592653005,
   1.778279410039,
   0.0,
   1.0,
   4.353387155072,
   -0.013548763853,
   0.996897420959,
   1.778279410039,
   0.0,
   1.0),
  ('sorted',
   3,
   0.008695652174,
   0.041260279377,
   0.009767307911,
   0.009077545809,
   4.365157060704,
   -0.001778858222,
   0.999592653005,
   1.778279410039,
   0.0,
   1.0,
   4.353387155072,
   -0.013548763853,
   0.996897420959,
   1.778279410039,
   0.0,
   1.0),
  ('stats',
   15,
   0.04347826087,
   0.136325835475,
   0.032271628583,
   0.031874569665,
   4.370661271274,
   0.003725352348,
   1.000853081524,
   1.778279410039,
   0.0,
   1.0,
   4.381795527266,
   0.014859608341,
   1.003402753926,
   1.778279410039,
   0.0,
   1.0),
  ('str',
   12,
   0.034782608696,
   0.116822183208,
   0.027654641496,
   0.026175313701,
   4.370025492123,
   0.003089573198,
   1.000707492222,
   1.778279410039,
   0.0,
   1.0,
   4.368786535242,
   0.001850616316,
   1.000423779133,
   1.778279410039,
   0.0,
   1.0),
  ('summarize',
   3,
   0.008695652174,
   0.041260279377,
   0.009767307911,
   0.009077545809,
   4.365157060704,
   -0.001778858222,
   0.999592653005,
   1.778279410039,
   0.0,
   1.0,
   4.353387155072,
   -0.013548763853,
   0.996897420959,
   1.778279410039,
   0.0,
   1.0),
  ('sys',
   3,
   0.008695652174,
   0.041260279377,
   0.009767307911,
   0.009077545809,
   4.365157060704,
   -0.001778858222,
   0.999592653005,
   1.778279410039,
   0.0,
   1.0,
   4.353387155072,
   -0.013548763853,
   0.996897420959,
   1.778279410039,
   0.0,
   1.0),
  ('t',
   7,
   0.020289855072,
   0.079082434423,
   0.018720728483,
   0.016676553761,
   4.368318479177,
   0.001382560251,
   1.00031659733,
   1.778279410039,
   0.0,
   1.0,
   4.35504506523,
   -0.011890853695,
   0.997277071632,
   1.778279410039,
   0.0,
   1.0),
  ('thresholds',
   7,
   0.020289855072,
   0.079082434423,
   0.018720728483,
   0.016676553761,
   4.368318479177,
   0.001382560251,
   1.00031659733,
   1.778279410039,
   0.0,
   1.0,
   4.35504506523,
   -0.011890853695,
   0.997277071632,
   1.778279410039,
   0.0,
   1.0),
  ('values',
   18,
   0.052173913043,
   0.15407857352,
   0.036474131846,
   0.037573825629,
   4.371153314874,
   0.004217395948,
   1.000965756317,
   1.778279410039,
   0.0,
   1.0,
   4.397254978773,
   0.030319059848,
   1.006942868045,
   3.162277660168,
   1.383998250129,
   1.778279410039),
  ('warn_mm',
   3,
   0.008695652174,
   0.041260279377,
   0.009767307911,
   0.009077545809,
   4.365157060704,
   -0.001778858222,
   0.999592653005,
   1.778279410039,
   0.0,
   1.0,
   4.353387155072,
   -0.013548763853,
   0.996897420959,
   1.778279410039,
   0.0,
   1.0),
  ('worst',
   6,
   0.017391304348,
   0.070465825179,
   0.016680968285,
   0.014776801773,
   4.367783507207,
   0.000847588282,
   1.000194092219,
   1.778279410039,
   0.0,
   1.0,
   4.353692692459,
   -0.013243226467,
   0.996967387039,
   1.778279410039,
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


def primary_map_from_freq(freq):
    freqs = [f for f in freq.values() if f > 0]
    if not freqs:
        return 0.0, 0.0
    out = nsb_raw(freqs)
    return out["primary"], out["map"]["a"]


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


def nsb_profile(ids):
    freq = frequencies(ids)
    n, v = len(ids), len(freq)
    vk = vk_of(freq)
    freqs = list(freq.values())
    h = plugin_from_freq(freq) if n else 0.0
    ln_v = math.log(v) if v > 1 else 0.0
    even = ratio(h, ln_v)
    plugin = (r12(h), r12(h / math.log(2)),
              r12(h / math.log(10)),
              r12(math.exp(h)) if n else 0.0,
              r12(even),
              r12(1 - even) if ln_v > 0 else 0.0,
              r12(ln_v - h) if v else 0.0)
    base = nsb_raw(freqs)
    primary = base["primary"]
    rows = base["rows"]
    grid = [(r["j"], r12(r["a"]), r12(r["log_rel"]),
             r12(r["w"]), r12(r["cum"]), r12(r["e"]),
             r12(r["hq"]), r12(r["hq"] - r["e"]))
            for r in rows]
    map_row = base["map"]
    a_map = map_row["a"] if map_row else 0.0
    alpha_mean = sum(r["w"] * r["a"] for r in rows)
    alpha_geo = math.exp(
        sum(r["w"] * math.log(r["a"]) for r in rows)
    ) if rows and n else 0.0
    alpha_median = 0.0
    for r in rows:
        if r["cum"] >= 0.5:
            alpha_median = r["a"]
            break
    weight_entropy = -sum(
        r["w"] * math.log(r["w"])
        for r in rows if r["w"] > 0)
    post_sd = math.sqrt(sum(
        r["w"] * (r["e"] - primary) ** 2 for r in rows))
    even_nsb = ratio(primary, ln_v)
    nsb_tuple = (
        r12(primary), r12(primary / math.log(2)),
        r12(primary / math.log(10)),
        r12(math.exp(primary)) if n else 0.0,
        r12(even_nsb),
        r12(1 - even_nsb) if ln_v > 0 else 0.0,
        r12(ln_v - primary) if v else 0.0,
        r12(primary - h), r12(ratio(primary - h, h)),
        r12(ratio(primary - h, ln_v - h)),
        r12(ratio(primary, h)), r12(alpha_mean),
        r12(alpha_geo), r12(alpha_median), r12(a_map),
        r12(map_row["w"]) if map_row else 0.0,
        r12(map_row["e"]) if map_row else 0.0,
        r12(map_row["hq"]) if map_row else 0.0,
        r12(map_row["hq"] - map_row["e"])
        if map_row else 0.0,
        r12(weight_entropy),
        r12(math.exp(weight_entropy)) if n else 0.0,
        r12(post_sd), r12(primary - 0.5 * post_sd),
        r12(primary + 0.5 * post_sd),
        r12(primary - post_sd), r12(primary + post_sd),
        r12(primary - 2 * post_sd),
        r12(primary + 2 * post_sd))

    def variant_row(label, value):
        return (label, r12(value),
                r12(value - primary),
                r12(ratio(value, primary)))

    variants = []
    for a in (0.01, 0.05, 0.1, 0.25, 0.5, 1, 2, 5, 10):
        big_a = n + v * a
        if big_a > 0 and v:
            e_val = digamma(big_a + 1) - sum(
                ((f + a) / big_a)
                * digamma(f + a + 1) for f in freqs)
            hq = -sum(((f + a) / big_a)
                      * math.log((f + a) / big_a)
                      for f in freqs)
        else:
            e_val = hq = 0.0
        variants.append(
            variant_row("fixed_e_%g" % a, e_val))
        variants.append(
            variant_row("fixed_hq_%g" % a, hq))
    even_js = [j for j in range(17) if j % 2 == 0]
    variants.append(variant_row(
        "grid_step_0.5",
        nsb_raw(freqs, js=even_js)["primary"]))
    variants.append(variant_row(
        "grid_trunc_a_le_1",
        nsb_raw(freqs, js=[j for j in range(17)
                           if ALPHAS[j] <= 1]
                )["primary"]))
    variants.append(variant_row(
        "grid_trunc_a_ge_0.01",
        nsb_raw(freqs, js=[j for j in range(17)
                           if ALPHAS[j] >= 0.01]
                )["primary"]))
    variants.append(variant_row(
        "prior_uniform_a",
        nsb_raw(freqs, log_prior=[
            math.log(a) for a in ALPHAS])["primary"]))
    variants.append(variant_row(
        "prior_sqrt_a",
        nsb_raw(freqs, log_prior=[
            0.5 * math.log(a)
            for a in ALPHAS])["primary"]))
    variants.append(variant_row(
        "n_half",
        nsb_raw(freqs, n=n / 2)["primary"]))
    variants.append(variant_row(
        "n_double",
        nsb_raw(freqs, n=2 * n)["primary"]))
    variants.append(variant_row(
        "v_plus1",
        nsb_raw(freqs, v=v + 1)["primary"]))
    variants.append(variant_row(
        "v_minus1",
        nsb_raw(freqs, v=max(v - 1, 1))["primary"]))
    v1, v2 = vk.get(1, 0), vk.get(2, 0)
    plus = nsb_raw(freqs + [1])["primary"] if n else 0.0
    if v1 > 0:
        reduced = list(freqs)
        reduced.remove(1)
        minus = nsb_raw(reduced)["primary"]
    else:
        minus = primary
    sensitivity = [variant_row("hapax_plus1", plus),
                   variant_row("hapax_minus1", minus)]
    ent_raw, rich_raw, sd_b = comparators_raw(ids)
    entropy_comp = [
        (label, r12(val), r12(val - primary),
         r12(ratio(val, primary)), r12(val - h),
         r12(ratio(val, h)),
         r12(ratio(val - primary, sd_b)),
         r12(ratio(val - h, sd_b)))
        for label, val in ent_raw]
    exp_nsb = math.exp(primary) if n else 0.0
    richness_comp = [
        (label, r12(val), r12(val - exp_nsb),
         r12(ratio(val, exp_nsb)))
        for label, val in rich_raw]
    shares = (r12(ratio(v1, v)), r12(ratio(v2, v)),
              r12(ratio(v - v1, v)), r12(ratio(v1, n)),
              r12(ratio(2 * v2, n)))
    big_a_map = n + v * a_map
    e_map = map_row["e"] if map_row else 0.0
    spectrum = []
    cum_type = cum_token = cum_ent = cum_exp = 0.0
    for k in range(1, 11):
        count = vk.get(k, 0)
        cum_type += ratio(count, v)
        cum_token += ratio(k * count, n)
        per_type = ((k / n) * (-math.log(k / n)) / h
                    if n and h > 0 else 0.0)
        group = count * per_type
        cum_ent += group
        q_map = (ratio(k + a_map, big_a_map)
                 if big_a_map > 0 else 0.0)
        mass = count * q_map
        contrib = (count * q_map
                   * (digamma(big_a_map + 1)
                      - digamma(k + a_map + 1))
                   / e_map
                   if e_map > 0 and big_a_map > 0
                   else 0.0)
        cum_exp += contrib
        spectrum.append(
            (k, count, r12(ratio(count, v)),
             r12(ratio(k * count, n)), r12(cum_type),
             r12(cum_token), r12(group), r12(cum_ent),
             r12(per_type), r12(mass), r12(contrib),
             r12(cum_exp)))
    gt_freqs = [f for f in freqs if f > 10]
    gt_group = sum(
        (f / n) * (-math.log(f / n)) / h
        for f in gt_freqs) if n and h > 0 else 0.0
    gt_mass = sum(ratio(f + a_map, big_a_map)
                  for f in gt_freqs) \
        if big_a_map > 0 else 0.0
    gt_contrib = sum(
        ratio(f + a_map, big_a_map)
        * (digamma(big_a_map + 1)
           - digamma(f + a_map + 1)) / e_map
        for f in gt_freqs) \
        if e_map > 0 and big_a_map > 0 else 0.0
    spectrum.append(
        ("gt10", len(gt_freqs),
         r12(ratio(len(gt_freqs), v)),
         r12(ratio(sum(gt_freqs), n)),
         r12(ratio(v, v)), r12(ratio(n, n)),
         r12(gt_group), r12(cum_ent + gt_group),
         0.0, r12(gt_mass), r12(gt_contrib),
         r12(cum_exp + gt_contrib)))
    eligible_ids = sorted(x for x, f in freq.items()
                          if f >= 3)
    per_id, raw_td, raw_od = [], {}, {}
    for ident in eligible_ids:
        f = freq[ident]
        p = ratio(f, n)
        term = -p * math.log(p) if p > 0 else 0.0
        q_map = (ratio(f + a_map, big_a_map)
                 if big_a_map > 0 else 0.0)
        occ_freq = dict(freq)
        occ_freq[ident] -= 1
        type_freq = {x: fx for x, fx in freq.items()
                     if x != ident}
        occ_s, occ_map = primary_map_from_freq(occ_freq)
        type_s, type_map = primary_map_from_freq(
            type_freq)
        raw_td[ident] = type_s - primary
        raw_od[ident] = occ_s - primary
        per_id.append(
            (ident, f, r12(p), r12(term),
             r12(ratio(term, h)), r12(q_map),
             r12(occ_s), r12(raw_od[ident]),
             r12(ratio(occ_s, primary)), r12(occ_map),
             r12(occ_map - a_map),
             r12(ratio(occ_map, a_map)),
             r12(type_s), r12(raw_td[ident]),
             r12(ratio(type_s, primary)),
             r12(type_map), r12(type_map - a_map),
             r12(ratio(type_map, a_map))))
    if eligible_ids:
        band_defs = [lambda d: d < -0.001,
                     lambda d: -0.001 <= d < -0.0001,
                     lambda d: -0.0001 <= d < 0,
                     lambda d: 0 <= d < 0.0001,
                     lambda d: 0.0001 <= d < 0.001,
                     lambda d: d >= 0.001]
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
                    stats4([raw_od[x]
                            for x in eligible_ids]),
                    [(len(b), b) for b in bands_e],
                    [entry(x) for x in by_desc[:10]],
                    [entry(x) for x in by_asc[:10]],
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
    return {"plugin": plugin, "grid": grid,
            "nsb": nsb_tuple, "primary": r12(primary),
            "variants": variants,
            "sensitivity": sensitivity,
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
            r"closure_report identifier-nsb",
            text, flags=re.IGNORECASE)
    return out


def doc_occurrences():
    return sum(len(re.findall(
        r"identifier-nsb", t,
        flags=re.IGNORECASE)) for t in doc_texts())


def test_closure_report_identifier_nsb_total():
    ids = identifier_stream()
    assert len(ids) == EXPECTED_TOTAL
    assert len(set(ids)) == EXPECTED_DISTINCT


def test_closure_report_identifier_nsb_maximum():
    ids = identifier_stream()
    assert max(frequencies(ids).values()) == (
        EXPECTED_MAX_FREQUENCY)
    assert at_frequency(ids, EXPECTED_MAX_FREQUENCY) \
        == EXPECTED_MAX_SORTED


def test_closure_report_identifier_nsb_minimum():
    ids = identifier_stream()
    assert min(frequencies(ids).values()) == (
        EXPECTED_MIN_FREQUENCY)
    assert at_frequency(ids, EXPECTED_MIN_FREQUENCY) \
        == EXPECTED_MIN_SORTED


def test_closure_report_identifier_nsb_plugin():
    profile = nsb_profile(identifier_stream())
    assert profile["plugin"] == EXPECTED_PLUGIN
    h = EXPECTED_PLUGIN[0]
    assert abs(EXPECTED_PLUGIN[1]
               - h / math.log(2)) < 1e-9
    assert abs(EXPECTED_PLUGIN[3]
               - math.exp(h)) < 1e-6


def test_closure_report_identifier_nsb_grid():
    profile = nsb_profile(identifier_stream())
    assert profile["grid"] == EXPECTED_GRID
    assert len(EXPECTED_GRID) == 17
    assert [r[0] for r in EXPECTED_GRID] == \
        list(range(17))
    weights = [r[3] for r in EXPECTED_GRID]
    assert abs(sum(weights) - 1.0) < 1e-9
    assert abs(EXPECTED_GRID[-1][4] - 1.0) < 1e-9
    assert max(r[2] for r in EXPECTED_GRID) == 0.0
    for row in EXPECTED_GRID:
        assert abs(row[1]
                   - 10 ** (-3 + 0.25 * row[0])) < 1e-9
        assert abs(row[7] - (row[6] - row[5])) < 1e-9


def test_closure_report_identifier_nsb_primary():
    profile = nsb_profile(identifier_stream())
    assert profile["nsb"] == EXPECTED_NSB
    assert profile["primary"] == EXPECTED_PRIMARY
    assert EXPECTED_NSB[0] == EXPECTED_PRIMARY
    weighted = sum(r[3] * r[5] for r in EXPECTED_GRID)
    assert abs(weighted - EXPECTED_PRIMARY) < 1e-9
    map_row = max(EXPECTED_GRID, key=lambda r: r[3])
    assert abs(EXPECTED_NSB[14] - map_row[1]) < 1e-9
    assert abs(EXPECTED_NSB[15] - map_row[3]) < 1e-9
    assert abs(EXPECTED_NSB[16] - map_row[5]) < 1e-9
    assert EXPECTED_NSB[22] <= EXPECTED_PRIMARY
    assert EXPECTED_NSB[23] >= EXPECTED_PRIMARY


def test_closure_report_identifier_nsb_variants():
    profile = nsb_profile(identifier_stream())
    assert profile["variants"] == EXPECTED_VARIANTS
    assert len(EXPECTED_VARIANTS) == 27
    assert profile["sensitivity"] == \
        EXPECTED_SENSITIVITY
    assert [r[0] for r in EXPECTED_SENSITIVITY] == [
        "hapax_plus1", "hapax_minus1"]
    for row in EXPECTED_VARIANTS:
        assert abs(row[2] - (row[1]
                   - EXPECTED_PRIMARY)) < 1e-9


def test_closure_report_identifier_nsb_comparators():
    profile = nsb_profile(identifier_stream())
    assert profile["entropy_comp"] == \
        EXPECTED_ENTROPY_COMP
    assert len(EXPECTED_ENTROPY_COMP) == 11
    assert profile["richness_comp"] == \
        EXPECTED_RICHNESS_COMP
    assert len(EXPECTED_RICHNESS_COMP) == 14
    assert profile["shares"] == EXPECTED_SHARES
    labels = [r[0] for r in EXPECTED_RICHNESS_COMP]
    assert labels[-1] == "ttr"
    assert abs(EXPECTED_RICHNESS_COMP[-1][1]
               - EXPECTED_DISTINCT
               / EXPECTED_TOTAL) < 1e-9


def test_closure_report_identifier_nsb_spectrum():
    profile = nsb_profile(identifier_stream())
    assert profile["spectrum"] == EXPECTED_SPECTRUM
    assert [r[0] for r in EXPECTED_SPECTRUM] == [
        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, "gt10"]
    assert sum(r[1] for r in EXPECTED_SPECTRUM) == \
        EXPECTED_DISTINCT
    assert EXPECTED_SPECTRUM[-1][4] == 1.0
    assert EXPECTED_SPECTRUM[-1][5] == 1.0
    assert abs(EXPECTED_SPECTRUM[-1][7] - 1.0) < 1e-9
    assert abs(EXPECTED_SPECTRUM[-1][11]
               - 1.0) < 1e-9


def test_closure_report_identifier_nsb_eligible():
    profile = nsb_profile(identifier_stream())
    assert profile["eligible"] == EXPECTED_ELIGIBLE


def test_closure_report_identifier_nsb_eligible_ids():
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
        assert abs(entry[2] - entry[1]
                   / EXPECTED_TOTAL) < 1e-9
        assert abs(entry[7] - (entry[6]
                   - EXPECTED_PRIMARY)) < 1e-6
        assert abs(entry[13] - (entry[12]
                   - EXPECTED_PRIMARY)) < 1e-6


def test_closure_report_identifier_nsb_eligible_order():
    top_f = [e[1] for e in EXPECTED_ELIGIBLE[4]]
    bottom_f = [e[1] for e in EXPECTED_ELIGIBLE[5]]
    assert top_f == sorted(top_f, reverse=True)
    assert bottom_f == sorted(bottom_f)
    for stats in EXPECTED_ELIGIBLE[1:3]:
        assert stats[2] <= stats[1] <= stats[3]
        assert stats[2] <= stats[0] <= stats[3]


def test_closure_report_identifier_nsb_summary():
    profile = nsb_profile(identifier_stream())
    assert profile["summary"] == EXPECTED_SUMMARY
    assert abs(EXPECTED_SUMMARY[0]
               - EXPECTED_DISTINCT / EXPECTED_TOTAL) < 1e-9
    assert abs(EXPECTED_SUMMARY[1]
               - EXPECTED_TOTAL / EXPECTED_DISTINCT) < 1e-9


def test_closure_report_identifier_nsb_bands():
    profile = nsb_profile(identifier_stream())
    assert profile["bands"] == EXPECTED_BANDS
    counts = {k: len(v)
              for k, v in EXPECTED_BANDS.items()}
    assert counts == EXPECTED_BAND_COUNTS
    assert sum(counts.values()) == EXPECTED_DISTINCT


def test_closure_report_identifier_nsb_top_shares():
    ids = identifier_stream()
    assert top_shares(ids) == EXPECTED_TOP_SHARES
    assert EXPECTED_TOP_SHARES[0] <= EXPECTED_TOP_SHARES[1]
    assert EXPECTED_TOP_SHARES[1] <= EXPECTED_TOP_SHARES[2]


def test_closure_report_identifier_nsb_top10():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (-kv[1], kv[0]))
    assert [(i + 1, ident, f) for i, (ident, f)
            in enumerate(ranked[:10])] == EXPECTED_TOP10


def test_closure_report_identifier_nsb_bottom10():
    freq = frequencies(identifier_stream())
    ranked = sorted(freq.items(),
                    key=lambda kv: (kv[1], kv[0]))
    assert [(i + 1, ident, f) for i, (ident, f)
            in enumerate(ranked[:10])] == EXPECTED_BOTTOM10


def test_closure_report_identifier_nsb_distribution():
    freq = frequencies(identifier_stream())
    dist = dict(sorted(Counter(freq.values()).items()))
    assert dist == EXPECTED_FOF
    assert sum(dist.values()) == EXPECTED_DISTINCT
    assert sum(f * c for f, c in dist.items()) == \
        EXPECTED_TOTAL


def test_closure_report_identifier_nsb_probes():
    gamma = 0.5772156649015328606
    assert abs(digamma(1) + gamma) < 1e-9
    assert abs(digamma(0.5)
               + gamma + 2 * math.log(2)) < 1e-9
    assert abs(digamma(2) - (1 - gamma)) < 1e-9
    empty = nsb_profile([])
    assert empty["primary"] == 0.0
    assert empty["eligible"][0] == 0
    assert empty["summary"] == [0.0, 0.0, 0.0, 0.0]
    single = nsb_profile(["a"])
    assert single["spectrum"][0][1] == 1
    repeated = nsb_profile(["a"] * 20)
    assert repeated["eligible"][0] == 1
    assert repeated["plugin"][0] == 0.0
    mixed = nsb_profile(["a", "b", "a", "c", "a", "b"])
    weights = [r[3] for r in mixed["grid"]]
    assert abs(sum(weights) - 1.0) < 1e-9
    e_vals = [r[5] for r in mixed["grid"]]
    assert min(e_vals) - 1e-9 <= mixed["primary"]
    assert mixed["primary"] <= max(e_vals) + 1e-9
    uniform = nsb_profile(["a", "b", "c", "d"] * 25)
    assert abs(uniform["plugin"][0]
               - round(math.log(4), 12)) < 1e-9
    assert uniform["primary"] > 0.0


def test_closure_report_identifier_nsb_first_last_doc():
    ids = identifier_stream()
    assert ids[0] == EXPECTED_FIRST
    assert ids[-1] == EXPECTED_LAST
    digest = hashlib.sha256(repr(ids).encode()).hexdigest()
    assert digest == EXPECTED_SHA256
    assert doc_anchors() == EXPECTED_DOC_ANCHORS
    assert doc_occurrences() == EXPECTED_DOC_OCCURRENCES
