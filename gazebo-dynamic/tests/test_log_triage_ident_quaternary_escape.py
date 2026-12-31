"""Identifier-quaternary-escape parity for log_triage.py (Issue #8692, static, no sim).

Target read as text, parsed with ast only; never imported/executed.
Identifiers in sequence order: Name.id, arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef.name, Attribute.attr,
keyword.arg (skip None), ordered by (lineno, col_offset) of owning
node, collection order tie-break, distinct case-sensitively.
Sequence x_1..x_N, N=total, V=distinct, f_i freq, p_i=f_i/N,
V_k counts at f_i==k (V_1 hapax, V_2 dis), mu=N/V (0.0 if V==0),
median type-7 Q(0.5), population std, floats 12dp (0.0 on
zero/non-positive denominator unless fallback stated). Digamma psi
via recurrence to x>=10 plus asymptotic (comparators only).
Plugin H=-sum p_i ln p_i (nats), H_bits=H/ln2, H_log10=H/ln10,
effective exp(H), evenness H/lnV, redundancy 1-evenness, gap lnV-H.
Primary QUATERNARY-ESCAPE-model profile: one pinned
PEM-style quaternary escape rendering (labelled pinned
rendering): header exactly
-----BEGIN IDENTIFIERS----- + CRLF; render each data
byte b as exactly 6 ASCII chars: backslash, lowercase
q, then 4 quaternary digits (0000-3333
representing 0-255 exactly, zero-padded; labelled), no separators;
resulting ASCII body wrapped at exactly 64 chars per
physical line except possibly the last (wrapping may
split an escape across lines, labelled),
lines joined CRLF, final line CRLF (zero lines / no
body CRLF if data_bytes==0), no trailing whitespace;
footer exactly -----END IDENTIFIERS----- + CRLF; no
other bytes. Total bytes = header + encoded body incl
CRLFs + footer; B_quaternary=8*total bytes.
Symbols distinct sorted, index 0..V-1,
Wlit=max(1,ceil(log2 V)) (0 if V==0); data symbols packed
MSB-first at Wlit bits: data_bits=N*Wlit,
data_bytes=ceil(data_bits/8), byte-padding
bits=data_bytes*8-data_bits. payload=data_bits;
header=B_quaternary-payload (container/encoding overhead incl
byte padding); control=B_quaternary-8*data_bytes.
Every split component/share pinned in container_bytes:
[header without CRLF,header CRLF,literal chars 0,
escape count=data_bytes,body chars=6*data_bytes,
line limit 64,body CRLF bytes (line CRLFs incl.
final),footer without CRLF,footer CRLF,total bytes,
physical lines,data_bytes,data_bits,byte-padding
bits,line breaks,code point count=data_bytes],
header fields [line limit,label,header bytes,footer
bytes,body content chars,escape count,physical lines,
data_bytes,total bytes,literal chars,backslash count,
zero-digit count,line breaks,max physical
line length,
mean physical line length,final CRLF bytes,checksum
bytes,physical line lengths,quaternary digit value
distribution (4 counts digits 0-3),byte map
offset 0,[quaternary digit count,error]], data_bytes,total
bytes,physical lines,body content chars,escape count,
byte-padding bits,data_bits,entries,[header bytes,
body bytes incl. CRLFs,footer bytes],[line limit,
label,data_bytes],label,backslash count,dict_bytes,
entries,extra,entry data list,extended,method,
quaternary-escape. Backslash/q/quaternary-digit char counts
each pinned (=escape count,=escape count,=4*escape count primary;
digit-value histogram pinned in distribution;
follow escape count and body length).
Inside data pinned: symbol bits data_bits, byte
padding.
Indices [core,[variants,N/V rows],sens,comparators,pairs_vs,shares]:
core [H,H_bits,H/ln10,exp(H),evenness,redundancy,gap,B_quaternary,
B_quaternary/N,redundancy B_quaternary/N-H_bits,ratio,efficiency
H_bits/(B_quaternary/N),excess B_quaternary-N*H_bits,header,payload,Wlit,
header bits,0,byte-padding bits,
container_bytes as above,header share,
control share,0,padding share,
0.0,payload share,payload/N,symbol count,symbol count,
match count 0,rep count 0,explicit count 0,symbol share,match share,
rep per entry,explicit per entry,covered by symbols,covered by
matches,covered literal share,covered match share,entry symbol-count distribution,match-length distribution (empty),match-offset
distribution (empty),[rep,explicit,0,entries],match-length classes
(all zero),offset classes (all zero),symbol
top-10,bottom-10 [id,occurrence count,share,Wlit],
first10,last10 symbols [index,identifier,symbol index,cumulative data bits],
prefix,savings,decode,comparisons,entry-size stats,match-length
stats (zero),offset stats (zero),symbol charge stats,entry profile
[entry,start+1,end,symbols,positions,0,0,
text-minus-data bytes,data_bytes,0,symbols,0,0,covered symbols,
covered match 0],rep-slot dist (empty),match-length dist (empty),offset dist (empty),
padding dist,symbol-charge dist,text-minus-data-bytes dist,distinct
offsets 0,distinct match lengths 0,data bits,match bits 0,payload]
stats [mean,median type-7,min,max,pop std].
prefix rows k sorted unique [1,2,4,8,16,32,64,128,256] cap k<=N
plus k=N: [k,symbols in prefix,bits=B_quaternary of prefix (full
container recomputed per prefix, labelled),bits/k,bits/k,
successive diff/ratio of bits, of bits/k, of bits/k] (first
diffs/ratios 0.0).
savings [[label,total,saving total-B_quaternary,saving/total,
B_quaternary/total]] vs fixed-length N*ceil(log2 V), literal-only
(data bits in container, no matches), stored 8+8N, 8N.
decode [ok,covered,bits consumed,B_quaternary,trailing]:
header/footer verified, line CRLFs stripped, body
length == 6*data_bytes, parse consecutive 6-char
escapes (backslash + lowercase q + 4 quaternary digits),
every 4-digit quaternary value 0000-3333 decodes to
exactly 0..255 (no out-of-range values exist), recover data
bytes, decoded byte count==data_bytes,
re-encoding recovered bytes under pinned rendering
reproduces pinned body exactly (canonical check),
non-quaternary digits (4-9), missing
backslash or q,
short escapes, non-ASCII
body chars
and trailing whitespace rejected, physical lines
<=64, unpacking Wlit symbols equals original
sequence, covered==N, consumed==B_quaternary, no trailing,
pinned True.
comparisons [[label,total,B_quaternary-total,B_quaternary/total,
total-B_quaternary]] vs QUATERNARY-ESCAPE, TERNARY-ESCAPE, DECIMAL-ESCAPE, BINARY-ESCAPE, HEX-ESCAPE, OCTAL-ESCAPE, SHELL-ESCAPE, REGEX-ESCAPE, JS-ESCAPE, CSS-ESCAPE, HTML-ENTITY, UNICODE-ESCAPE, UTF7, PUNYCODE, PERCENT-ENCODING, QUOTED-PRINTABLE, BASE91, Z85, BASE45, BASE62, BASE58, BASE85, BASE16, BASE32, BASE64, YENC, XXE, UUE, HQX, HOG, GRP, WAD, PAK, ZOO, ARC, LHA, ARJ, CAB, RAR, AR, CPIO, TAR, 7Z, ZIP, ZLIB, GZIP, XZ, BZIP2, LZX,
LZNT1, LZRW, LZJB, LZF, LZMA, LZO, SNAPPY, LZ4, ZSTD, BROTLI,
DEFLATE, LZSS, LZW, LZ77, adaptive-Huffman, Elias
delta/gamma/omega, package-merge L=10, Golomb m* (1..64),
static Huffman, Shannon-length, fixed, 8N, arithmetic
ideal/+2, tANS L=4096, rANS M=4096, DMC, Re-Pair, CTW D=2,
PPM K=2 PPM-C, BWT-MTF, LZ78 as previously pinned.
variants rows [label,N',V',B',B'/N',header,payload,
delta vs primary B_quaternary/N,ratio,decode ok,symbols,
symbols,matches,rep,explicit]: line=76; line=72; no
wrapping (single CRLF-terminated line, labelled);
wrap on escape boundaries only, max 60 chars/line
(labelled); no zero-padding, minimal quaternary digits
(labelled; decode by backtracking parse to exactly
data_bytes escapes in encoder form, labelled
assumption); ternary escape backslash-t + 6 ternary
digits of raw byte b (labelled; Issue text
"quaternary escape \t + 6 quaternary digits"
read as the previously pinned ternary escape,
labelled assumption); decimal escape backslash-d-DDD of raw byte b
(labelled); decimal entity ampersand-hash-DDD-
semicolon of U+0100+b (labelled); binary escape
backslash-b + 8 binary digits of raw byte b (labelled);
hex escape backslash-x-XX of raw byte b (labelled);
octal escape backslash-OOO of
raw byte b (labelled); shell ANSI-C escape
dollar-quote-backslash-u-01XX-quote of U+0100+b
(labelled); regex escape
backslash-x-brace-1XX-brace (labelled); JS escape
backslash-u-brace-1XX-brace (labelled); CSS escape
backslash-0001XX (labelled); HTML entity
ampersand-hash-x-1XX-semicolon (labelled); byte map
chr(b) printable ASCII literal except backslash and
control/non-ASCII bytes as pinned quaternary escapes
(labelled); 4-byte
double-SHA256 checksum appended to data before
mapping/encoding (labelled); LF line endings; longer
label IDENTIFIERS DATA (labelled); no header/footer
(labelled non-canonical); header/footer excluded;
CRLFs excluded; container excluded (data_bits only);
data 8-bit symbols; data UTF-8 newline; data
dict+stream; reversed; hapax-merged; hapax-removed;
dis-merged (f_i<2 merged, literally); cap 2,3,5;
first/second-half, even/odd positions.
N/V rows: B_quaternary denominator N/2,2N [label,value,delta,ratio];
literal width recomputed at V replaced V_1 / V-V_1:
header+ceil(log2 Vx)*symbols [label,total,delta,ratio]
(labelled approximation).
sens variant rows: drop-one-hapax-type (alphabetically first
hapax type removed entirely; identity if V_1=0);
duplicate-hapax-occurrences (each hapax occurrence duplicated
immediately after itself -- labelled rule).
comparators [QUATERNARY-ESCAPE bits/token,TERNARY-ESCAPE,DECIMAL-ESCAPE,BINARY-ESCAPE,HEX-ESCAPE,OCTAL-ESCAPE,SHELL-ESCAPE,REGEX-ESCAPE,JS-ESCAPE,CSS-ESCAPE,HTML-ENTITY,UNICODE-ESCAPE,UTF7,PUNYCODE,PERCENT-ENCODING,QUOTED-PRINTABLE,BASE91,Z85,BASE45,BASE62,BASE58,BASE85,BASE16,BASE32,BASE64,YENC,XXE,UUE,HQX,HOG,GRP,WAD,PAK,ZOO,ARC,LHA,ARJ,CAB,RAR,AR,CPIO,TAR,7Z,ZIP,ZLIB,GZIP,XZ,BZIP2,LZX,LZNT1,LZRW,LZJB,LZF,
LZMA,LZO,SNAPPY,LZ4,ZSTD,BROTLI,DEFLATE,LZSS,LZW,LZ77,
adaptive-Huffman,Elias delta/gamma/omega,package-merge L=10,
Golomb,m*,tANS,E,rANS,E,DMC,states,Re-Pair B_rep/N,G/N,CTW D=2,
PPM K=2 PPM-C,escapes/token,BWT-MTF,R/M,LZ78,normalized
complexity,Huffman L_huff,redundancy,Shannon expected,fixed
bits,arithmetic L_ideal/N,(L_ideal+2)/N,adaptive arithmetic
alpha=0.5,simple-good-turing H_sgt,H_full,stupid-backoff,Katz,
Jelinek-Mercer,Kneser-Ney,modified,Witten-Bell H_wb,H_full_wb,
Perks,Laplace,Jeffreys,Wolpert-Wolf,NSB,Miller-Madow,
Panzeri-Treves,Grassberger,Hausser-Strimmer,Chao-Shen,jackknife,
Renyi-2,Basharin sd_b,Var_b,Simpson,Gini-Simpson,Berger-Parker,
Chao1,Chao1_bc,jack1,jack2,bootstrap,Good-Turing V/C,Zelterman,
Chao-Bunge,Chao-Lee,Efron-Thisted/Good-Toulmin S_10(1.0),
Margalef,Menhinick,TTR] (as previously defined; entropies nats).
pairs_vs entropy comparators in bits diffs/ratios vs H_bits and
vs B_quaternary/N, Basharin sd units vs both; richness diffs/ratios
vs exp(H) and vs 2^(B_quaternary/N).
shares [V_1/V,V_2/V,(V-V_1)/V,V_1/N,2V_2/N].
Spectrum k=1..10,>10: [k,V_k,type share,token share,cum type,
cum token,plugin term share,cum,QUATERNARY-ESCAPE bits share (position
charge: Wlit data bits per position, all container/padding
bits split over N, labelled; allocated bits summed over
f_i==k / B_quaternary),cum,mean allocated bits/token in class,mean
first-occurrence position] cumulative at >10.
Eligible f_i>=3 per-id [id,f_i,p_i,self-information,-p_i ln p_i,
share H,tokens covering type,occurrences covered by match
tokens,allocated QUATERNARY-ESCAPE bits,share B_quaternary,loo H_bits,delta,ratio,
B_quaternary/N',delta,ratio,B' loo,lot H_bits,delta,ratio,B_quaternary/N',
delta,ratio,B' lot] loo=remove first occurrence full QUATERNARY-ESCAPE rerun,
lot=exclude all occurrences rerun.
Agg count+mean/median/min/max lot B_quaternary/N delta,loo delta;
lot bands (-inf,-0.1),[-0.1,-0.01),[-0.01,0),[0,0.01),[0.01,0.1),
[0.1,inf); top/bottom-10 eligible [id,f_i,self-information,
items covering,match-covered,lot delta,loo delta].
First-10/last-10 sequence occurrences in rankings test.
Zero identifier-quaternary-escape anchors in repo Markdown
(code search total_count=0) -- code-only divergence pinned.
"""
import ast
import collections
import hashlib
import heapq
import math
import pathlib
import unittest

TARGET = pathlib.Path(__file__).resolve().parents[1] / "scripts" / "log_triage.py"
MD_ANCHORS = []
def _profile(seq, freq):
    total=len(seq); n=len(freq)
    def r(x):
        v=round(float(x),12); return 0.0 if v==0 else v
    def div(a,b): return a/b if b>0 else 0.0
    def q(vals,p):
        if not vals: return 0.0
        s=sorted(vals); h=(len(s)-1)*p
        lo,hi=math.floor(h),math.ceil(h)
        return s[lo]+(h-lo)*(s[hi]-s[lo])
    def mean(vals): return sum(vals)/len(vals) if vals else 0.0
    def pstd(vals,m=None):
        if not vals: return 0.0
        m=mean(vals) if m is None else m
        return math.sqrt(sum((v-m)**2 for v in vals)/len(vals))
    def agg4(vals):
        if not vals: return [0.0,0.0,0.0,0.0]
        return [r(mean(vals)),r(q(vals,0.5)),r(min(vals)),r(max(vals))]
    def vk_of(fr):
        c=collections.Counter(fr.values()); return {k:c.get(k,0) for k in range(1,11)}
    def psi(x):
        if x<=0: return 0.0
        acc=0.0
        while x<10:
            acc-=1.0/x; x+=1.0
        inv=1.0/x; inv2=inv*inv
        return acc+math.log(x)-0.5*inv-inv2/12.0+inv2*inv2/120.0-inv2*inv2*inv2/252.0
    def G(k):
        return psi(k)+0.5*((-1)**k)*(psi((k+1)/2)-psi(k/2))
    def entropy_p(ps):
        return -sum(p*math.log(p) for p in ps if p>0)
    def entropy(fr):
        N=sum(fr.values())
        if N<=0: return 0.0
        return entropy_p([f/N for f in fr.values()])
    def hs(fr):
        N=sum(fr.values()); V=len(fr)
        if N<=0 or V==0: return 0.0
        ps=[f/N for f in fr.values()]; t=1.0/V
        S2=sum(p*p for p in ps); D=S2-1.0/V; U=1-S2
        lam_raw=U/((N-1)*D) if N>1 and D>0 else 0.0
        lam=min(1.0,max(0.0,lam_raw))
        return entropy_p([lam*t+(1-lam)*p for p in ps])
    def nsb_H(fr):
        fs=list(fr.values()); N=sum(fs); V=len(fs)
        if N<=0 or V==0: return 0.0
        rows=[]
        for j in range(17):
            a=10**(-3+0.25*j); A=N+V*a
            L=(math.lgamma(V*a)-math.lgamma(N+V*a)
               +sum(math.lgamma(f+a)-math.lgamma(a) for f in fs))
            E=psi(A+1)-sum(((f+a)/A)*psi(f+a+1) for f in fs)
            rows.append((L,E))
        Lmax=max(x[0] for x in rows)
        ex=[math.exp(x[0]-Lmax) for x in rows]; s=sum(ex)
        return sum((e/s)*x[1] for e,x in zip(ex,rows)) if s>0 else 0.0
    def dirichlet_H(fr,beta):
        fs=list(fr.values()); N=sum(fs); V=len(fs)
        if N<=0 or V==0: return 0.0
        A=N+V*beta
        if A<=0: return 0.0
        return psi(A+1)-sum(((f+beta)/A)*psi(f+beta+1) for f in fs)
    def wb(fr):
        N=sum(fr.values()); V=len(fr); Vk=vk_of(fr); V1=Vk[1]
        R=div(V1,N+V1)
        qs=[div(f,N+V1) for f in fr.values()] if N+V1>0 else []
        Hwb=entropy_p(qs)
        Hfull=Hwb+(R*math.log(V1/R) if V1>0 and R>0 else 0.0)
        return Hwb,Hfull
    def kn(fr,D=0.75):
        N=sum(fr.values()); V=len(fr)
        lam=div(D*V,N)
        qmap={v:(max(f-D,0)/N+div(lam,V) if N>0 and V>0 else 0.0) for v,f in fr.items()}
        return lam,qmap,entropy_p(list(qmap.values()))
    def mkn(fr):
        N=sum(fr.values()); V=len(fr); Vk=vk_of(fr)
        V1,V2,V3,V4=Vk[1],Vk[2],Vk[3],Vk[4]
        Y=div(V1,V1+2*V2)
        D1=1-2*Y*div(V2,V1) if V1>0 else 0.0
        D2=2-3*Y*div(V3,V2) if V2>0 else 0.0
        D3=3-4*Y*div(V4,V3) if V3>0 else 0.0
        c1=min(1.0,max(0.0,D1)); c2=min(2.0,max(0.0,D2)); c3=min(3.0,max(0.0,D3))
        def Df(f): return c1 if f==1 else c2 if f==2 else c3
        lam=div(sum(Df(f) for f in fr.values()),N)
        qmap={v:(max(f-Df(f),0)/N+div(lam,V) if N>0 and V>0 else 0.0) for v,f in fr.items()}
        return Y,D1,D2,D3,c1,c2,c3,lam,qmap,entropy_p(list(qmap.values()))
    def jm(fr,lam=0.1,weights=None):
        N=sum(fr.values()); V=len(fr)
        if N<=0 or V==0: return {},0.0
        if weights is None:
            u={v:1.0/V for v in fr}
        else:
            tot=sum(weights.values())
            u={v:(weights[v]/tot if tot>0 else 0.0) for v in fr}
        qmap={v:(1-lam)*(fr[v]/N)+lam*u[v] for v in fr}
        return qmap,entropy_p(list(qmap.values()))
    def lam_wb(fr):
        N=sum(fr.values()); Vkx=vk_of(fr)
        return div(Vkx[1],N+Vkx[1])
    def katz(fr,K=5,d=0.75,weights=None,Nx=None,Vx=None):
        N=sum(fr.values()) if Nx is None else Nx; V=len(fr)
        if V==0 or N<=0: return {},0.0,0.0,0.0,[],[]
        S=[v for v,f in fr.items() if f>K]; B=[v for v,f in fr.items() if f<=K]
        if weights is None:
            u={v:1.0/(Vx if Vx else V) for v in fr}
        else:
            tot=sum(weights.values()); u={v:(weights[v]/tot if tot>0 else 0.0) for v in fr}
        qmap={v:(fr[v]-d)/N for v in S}
        R=1-sum(qmap.values())
        if not B:
            tot=sum(qmap.values())
            if tot>0: qmap={v:q/tot for v,q in qmap.items()}
            return qmap,entropy_p(list(qmap.values())),R,0.0,S,B
        denom=sum(u[v] for v in B)
        alpha=R/denom if denom>0 else 0.0
        for v in B: qmap[v]=alpha*u[v]
        return qmap,entropy_p(list(qmap.values())),R,alpha,S,B
    def sb(fr,K=5,alpha=0.4,weights=None,Nx=None,Vx=None):
        N=sum(fr.values()) if Nx is None else Nx; V=len(fr)
        if V==0 or N<=0: return {},0.0,0.0,[],[],{}
        S=[v for v,f in fr.items() if f>K]; B=[v for v,f in fr.items() if f<=K]
        if weights is None:
            u={v:1.0/(Vx if Vx else V) for v in fr}
        else:
            tot=sum(weights.values()); u={v:(weights[v]/tot if tot>0 else 0.0) for v in fr}
        rmap={v:(fr[v]/N if v in S else alpha*u[v]) for v in fr}
        Z=sum(rmap.values())
        qmap={v:(rmap[v]/Z if Z>0 else 0.0) for v in fr}
        return qmap,entropy_p(list(qmap.values())),Z,S,B,rmap

    Vk=vk_of(freq); V1,V2=Vk[1],Vk[2]
    mu=div(total,n); H=entropy(freq); LN2=math.log(2); Hbits=div(H,LN2)
    ps={v:f/total for v,f in freq.items()} if total>0 else {}
    S2=sum(p*p for p in ps.values()); lnV=math.log(n) if n>1 else 0.0
    SENT="\x00sentinel"
    def clog2(x):
        x=int(x)
        return 0 if x<=1 else (x-1).bit_length()
    def sortkey(v): return (0,v) if isinstance(v,int) else (1,str(v))
    def ppm(tokens,K=2,method="C",update_all=True,minus1_V=None):
        tokens=list(tokens); N=len(tokens)
        Vx=len(set(tokens))
        Vm=Vx if minus1_V is None else minus1_V
        contexts={o:{} for o in range(K+1)}
        bits_list=[]; orders=[]; esc={o:0 for o in range(K+1)}
        for t,x in enumerate(tokens):
            prob=1.0; coded=None
            for o in range(K,-1,-1):
                if o>t:
                    esc[o]+=1; continue
                ctx=tuple(tokens[t-o:t]) if o>0 else ()
                counter=contexts[o].get(ctx)
                if not counter:
                    esc[o]+=1; continue
                T=sum(counter.values()); D=len(counter); c=counter.get(x,0)
                if method=="A":
                    if c>0: prob*=c/(T+1); coded=o; break
                    prob*=1/(T+1); esc[o]+=1
                elif method=="B":
                    if c>0: prob*=(c-0.5)/T; coded=o; break
                    prob*=D/(2*T); esc[o]+=1
                elif method=="D":
                    if c>0: prob*=(2*c-1)/(2*T); coded=o; break
                    prob*=D/(2*T); esc[o]+=1
                else:
                    if c>0: prob*=c/(T+D); coded=o; break
                    prob*=D/(T+D); esc[o]+=1
            if coded is None:
                coded=-1; prob*=1.0/max(Vm,1)
            bits_list.append(-math.log(prob,2) if prob>0 else 0.0)
            orders.append(coded)
            hi=K if update_all else max(coded,0)
            for o in range(min(hi,t)+1):
                ctx=tuple(tokens[t-o:t]) if o>0 else ()
                contexts[o].setdefault(ctx,collections.Counter())[x]+=1
        B=sum(bits_list)
        return dict(N=N,V=Vx,B=B,bpt=div(B,N),bits=bits_list,orders=orders,
                    esc=esc,esc_total=sum(esc.values()),
                    esc_pt=div(sum(esc.values()),N),
                    coded_max_share=div(sum(1 for o in orders if o==K),N),
                    contexts=contexts,K=K)

    def ctw(tokens,D=2,alpha=0.5,w=0.5,Vx=None):
        tokens=list(tokens); N=len(tokens)
        V=len(set(tokens)) if Vx is None else Vx
        nodes={}
        def logaddexp(a,b):
            m=max(a,b); return m+math.log(math.exp(a-m)+math.exp(b-m))
        bits_list=[]; probs=[]
        for t,x in enumerate(tokens):
            maxd=min(D,t)
            path=[tuple(tokens[t-d:t]) for d in range(maxd+1)]
            old=[nodes.get(ctx) for ctx in path]
            root_old=old[0][3] if old[0] else 0.0
            newPe=[]; newPw=[0.0]*(maxd+1); newCS=[0.0]*(maxd+1)
            for d,ctx in enumerate(path):
                nd=old[d]; c=nd[0].get(x,0) if nd else 0; T=nd[1] if nd else 0
                inc=math.log((c+alpha)/(T+alpha*V)) if V>0 else 0.0
                newPe.append((nd[2] if nd else 0.0)+inc)
            for d in range(maxd,-1,-1):
                nd=old[d]; cs=nd[4] if nd else 0.0
                if d==D:
                    newPw[d]=newPe[d]; newCS[d]=cs
                else:
                    if d<maxd:
                        child_old=old[d+1][3] if old[d+1] else 0.0
                        cs=cs+(newPw[d+1]-child_old)
                    newCS[d]=cs
                    newPw[d]=logaddexp(math.log(w)+newPe[d],math.log(1-w)+cs) if 0<w<1 else newPe[d]
            pt=math.exp(newPw[0]-root_old) if N else 1.0
            probs.append(pt); bits_list.append(-math.log(pt,2) if pt>0 else 0.0)
            for d,ctx in enumerate(path):
                nd=nodes.get(ctx)
                if nd is None:
                    nd=[{},0,0.0,0.0,0.0]; nodes[ctx]=nd
                nd[0][x]=nd[0].get(x,0)+1; nd[1]+=1
                nd[2]=newPe[d]; nd[3]=newPw[d]; nd[4]=newCS[d]
        B=sum(bits_list)
        root=nodes.get((),[{},0,0.0,0.0,0.0])
        we=math.exp(math.log(w)+root[2]-root[3]) if (root[3]!=0 or root[2]!=0) else w
        return dict(N=N,V=V,B=B,bpt=div(B,N),bits=bits_list,probs=probs,
                    nodes=nodes,root_logPw=root[3],root_logPe=root[2],w_e=we,D=D)
    def kt_depth(tokens,depth,alpha=0.5,Vx=None):
        tokens=list(tokens); V=len(set(tokens)) if Vx is None else Vx
        contexts={}; bits=0.0
        for t,x in enumerate(tokens):
            d=min(depth,t); ctx=tuple(tokens[t-d:t]) if d>0 else ()
            counter=contexts.get(ctx,{}); T=sum(counter.values())
            qq=(counter.get(x,0)+alpha)/(T+alpha*V) if V>0 else 1.0
            bits+=-math.log(qq,2)
            counter[x]=counter.get(x,0)+1; contexts[ctx]=counter
        return bits,div(bits,len(tokens))
    def cyc_order(ranks):
        m=len(ranks)
        if m==0: return []
        order=sorted(range(m),key=lambda i:ranks[i]); cls=[0]*m
        for i in range(1,m):
            cls[order[i]]=cls[order[i-1]]+(1 if ranks[order[i]]!=ranks[order[i-1]] else 0)
        k=1
        while k<m:
            order=sorted(order,key=lambda i:(cls[i],cls[(i+k)%m]))
            new=[0]*m
            for i in range(1,m):
                a,b=order[i-1],order[i]
                new[b]=new[a]+(1 if (cls[a],cls[(a+k)%m])!=(cls[b],cls[(b+k)%m]) else 0)
            cls=new
            if cls[order[-1]]==m-1: break
            k*=2
        return order
    def bwt_mtf(tokens):
        tokens=list(tokens); N=len(tokens)
        alpha=sorted(set(tokens),key=sortkey)
        s=tokens+[SENT]
        rank={SENT:0}; rank.update({v:i+1 for i,v in enumerate(alpha)})
        ranks=[rank[t] for t in s]; M=len(s); order=cyc_order(ranks)
        L=[s[i-1] for i in order] if M else []
        runs=0; prev=None
        for sym in L:
            if sym!=prev: runs+=1; prev=sym
        lst=[SENT]+alpha; mtf=[]
        for sym in L:
            j=lst.index(sym); mtf.append(j)
            if j: lst.insert(0,lst.pop(j))
        H_mtf=entropy(collections.Counter(mtf))/LN2 if mtf else 0.0
        B=M*H_mtf
        return B,div(B,N),runs,div(runs,M)
    def lz78_bits(tokens):
        dictionary=set(); bits=0; i=0; N=len(tokens)
        lit=clog2(max(len(set(tokens)),1)); c=0
        while i<N:
            L=0
            while i+L<N and tuple(tokens[i:i+L+1]) in dictionary: L+=1
            if i+L>=N:
                bits+=clog2(max(len(dictionary),1)); c+=1; break
            bits+=clog2(max(len(dictionary),1))+lit
            dictionary.add(tuple(tokens[i:i+L+1])); c+=1; i+=L+1
        return c,bits
    def huffman_lengths(weights):
        ids=sorted(weights)
        if not ids: return {}
        if len(ids)==1: return {ids[0]:1}
        heap=[]
        for rank,v in enumerate(ids):
            node=[float(weights[v]),0,v,rank,v,None,None]
            heapq.heappush(heap,(node[0],node[1],node[2],node[3],node))
        seqn=len(ids)
        while len(heap)>1:
            left=heapq.heappop(heap)[4]; right=heapq.heappop(heap)[4]
            node=[left[0]+right[0],1+max(left[1],right[1]),
                  min(left[2],right[2]),seqn,None,left,right]; seqn+=1
            heapq.heappush(heap,(node[0],node[1],node[2],node[3],node))
        lengths={}; stack=[(heap[0][4],0)]
        while stack:
            node,d=stack.pop()
            if node[4] is not None: lengths[node[4]]=d
            else:
                stack.append((node[6],d+1)); stack.append((node[5],d+1))
        return lengths
    lengths=huffman_lengths({v:float(f) for v,f in freq.items()})
    Lhuff=sum(ps[v]*lengths[v] for v in freq) if freq else 0.0
    huff_total=sum(freq[v]*lengths[v] for v in freq)
    sh={v:(0 if ps[v]>=1 else math.ceil(-math.log(ps[v],2))) for v in freq}
    exp_sh=sum(ps[v]*sh[v] for v in freq) if freq else 0.0
    fixed=math.ceil(math.log(n,2)) if n>1 else 0
    Lideal=total*Hbits; Lterm=Lideal+2 if total>0 else 0.0
    def sym_key(sym):
        return (0,str(sym[1])+')') if sym[0]=='R' else (1,str(sym[1])+"'")
    def repair(tokens,tie="small",mode="overlap",thresh=2,cap=None):
        S=[('T',t) for t in tokens]; rules=[]; rounds=[]
        yield_len={}; depth={}
        while len(S)>1:
            if cap is not None and len(rounds)>=cap: break
            counts={}; first={}
            for i in range(len(S)-1):
                pr=(S[i],S[i+1])
                counts[pr]=counts.get(pr,0)+1
                if pr not in first: first[pr]=i
            if mode=="nonoverlap":
                pos={}
                for i in range(len(S)-1):
                    pos.setdefault((S[i],S[i+1]),[]).append(i)
                eff={}
                for pr,ps_ in pos.items():
                    c=0; nxt=-1
                    for p in ps_:
                        if p>=nxt: c+=1; nxt=p+2
                    eff[pr]=c
            else:
                eff=counts
            mx=max(eff.values()) if eff else 0
            if mx<thresh: break
            cand=[pr for pr,c in eff.items() if c==mx]
            if tie=="large":
                pr=max(cand,key=lambda pr:(sym_key(pr[0]),sym_key(pr[1])))
            elif tie=="earliest":
                pr=min(cand,key=lambda pr:(first[pr],sym_key(pr[0]),sym_key(pr[1])))
            else:
                pr=min(cand,key=lambda pr:(sym_key(pr[0]),sym_key(pr[1])))
            k=len(rules)+1; R=('R',k); rules.append(pr)
            ya=yield_len.get(pr[0],1); yb=yield_len.get(pr[1],1)
            yield_len[R]=ya+yb
            depth[R]=1+max(depth.get(pr[0],0),depth.get(pr[1],0))
            before=len(S); newS=[]; i=0; repl=0
            while i<len(S):
                if i<len(S)-1 and S[i]==pr[0] and S[i+1]==pr[1]:
                    newS.append(R); i+=2; repl+=1
                else:
                    newS.append(S[i]); i+=1
            S=newS
            rounds.append([k,repr(pr),counts[pr],repl,before,len(S),yield_len[R]])
        return dict(S=S,rules=rules,rounds=rounds,yield_len=yield_len,depth=depth)
    def expand(S,rules):
        out=[]
        for sym in S:
            if sym[0]=='T': out.append(sym[1])
            else:
                stack=[sym]
                while stack:
                    x=stack.pop()
                    if x[0]=='T': out.append(x[1])
                    else:
                        a,b=rules[x[1]-1]; stack.append(b); stack.append(a)
        return out
    def rep_metrics(tokens,**kw):
        tokens=list(tokens); N=len(tokens); V=len(set(tokens))
        res=repair(tokens,**kw); Rc=len(res["rules"]); M=len(res["S"])
        Gsz=M+2*Rc; A=V+Rc
        B=Gsz*clog2(A) if A>1 else 0
        return dict(res=res,N=N,V=V,Rc=Rc,M=M,G=Gsz,A=A,B=B,bpt=div(B,N),
                    Gn=div(Gsz,N),redundancy=div(B,N)-Hbits)

    zc=ctw(seq); ctw_total=zc["B"]; ctw_bpt=zc["bpt"]
    zp=ppm(seq); ppm_total=zp["B"]; ppm_bpt=zp["bpt"]; ppm_esc_pt=zp["esc_pt"]
    bwt_total,bwt_bpt,bwt_R,bwt_RM=bwt_mtf(seq)
    lz_c,lz_bits=lz78_bits(seq); lz_bpt=div(lz_bits,total)
    lz_norm=lz_c*math.log(total,2)/total if total>1 else 0.0
    prim_rep=rep_metrics(seq); rep_total=float(prim_rep["B"])
    rep_bpt=prim_rep["bpt"]; rep_Gn=prim_rep["Gn"]
    def dmc_full(tokens,**kw):
        tokens=list(tokens); N=len(tokens); V=len(set(tokens))
        alpha0=kw.get("alpha0",0.5); T=kw.get("T",4); beta=kw.get("beta",0.5)
        guard=kw.get("guard",True); reset=kw.get("reset",True)
        def new_state(b,e,C,nxt,default):
            return dict(b=b,e=dict(e),C=C,next=dict(nxt),default=default,tc={},visits=0)
        states=[new_state(alpha0,{},V*alpha0,{},0)]
        cur=0; clones=0; B=0.0; rows=[]; snaps=[]
        for x in tokens:
            coded=cur; st=states[cur]
            c=st["e"].get(x,st["b"])
            p=div(1,V) if st["C"]<=0 else c/st["C"]
            bits=-math.log(p,2) if p>0 else 0.0
            B+=bits; before=st["visits"]; st["visits"]+=1
            st["e"][x]=c+1; st["C"]+=1; st["tc"][x]=st["tc"].get(x,0)+1
            tcx=st["tc"][x]; dest=st["next"].get(x,st["default"])
            dvb=before if dest==cur else states[dest]["visits"]
            cloned=False
            if tcx>=T and (not guard or dvb>tcx):
                ds=states[dest]; nd=len(states)
                states.append(new_state(beta*ds["b"],
                    {a:beta*v for a,v in ds["e"].items()},beta*ds["C"],
                    ds["next"],nd if ds["default"]==dest else ds["default"]))
                st["next"][x]=nd
                if reset: st["tc"][x]=0
                cur=nd; clones+=1; cloned=True
            else:
                cur=dest
            rows.append([x,coded,r(p),r(bits),cloned])
            snaps.append((B,len(states),clones))
        return dict(B=B,bpt=div(B,N),states=states,clones=clones,rows=rows,
                    snaps=snaps,cur=cur,N=N,V=V)

    _dmc=dmc_full(seq); dmc_total=_dmc["B"]; dmc_bpt=_dmc["bpt"]
    dmc_states=len(_dmc["states"])
    def rans_full(tokens,M=None,alloc="primary",alpha_order="asc",
                  forward=False,L=1<<23,flush=4):
        tokens=list(tokens); N=len(tokens); fr=collections.Counter(tokens)
        V=len(fr)
        if V==0 or N==0:
            return dict(N=N,V=V,M=0,Mbits=0,replaced=False,q={},C={},
                        cross=0.0,Hq=0.0,x_final=L,E=0,B=0.0,bpt=0.0,
                        rows=[],emitted=[],decode_ok=True,decode_final=L,
                        consumed=0,emit_counts=[0,0,0])
        if M is None:
            M=4096 if V<=4096 else 1<<math.ceil(math.log(2*V,2))
            replaced=False
        elif M<V:
            M=1<<math.ceil(math.log(2*V,2)); replaced=True
        else:
            replaced=False
        Mbits=int(round(math.log(M,2)))
        if alpha_order=="freq":
            alpha=sorted(fr,key=lambda a:(-fr[a],a))
        else:
            alpha=sorted(fr)
        if alloc=="pure":
            raw={a:M*fr[a]/N for a in alpha}
            q={a:max(1,math.floor(raw[a])) for a in alpha}
            while sum(q.values())>M:
                cand=[a for a in alpha if q[a]>1]
                if not cand: break
                a=max(cand,key=lambda a:(q[a],a)); q[a]-=1
            order=sorted(alpha,key=lambda a:(-(raw[a]-math.floor(raw[a])),
                                             -fr[a],a))
            i=0
            while sum(q.values())<M:
                q[order[i%len(order)]]+=1; i+=1
        else:
            R=M-V; q={a:1 for a in alpha}
            raw={a:R*fr[a]/N for a in alpha}
            base={a:math.floor(raw[a]) for a in alpha}
            for a in alpha: q[a]+=base[a]
            rem=M-sum(q.values())
            order=sorted(alpha,key=lambda a:(-(raw[a]-base[a]),-fr[a],a))
            for a in order[:rem]: q[a]+=1
        C={}; c=0
        for a in alpha: C[a]=c; c+=q[a]
        cross=-sum((fr[a]/N)*math.log(q[a]/M,2) for a in alpha)
        Hq=-sum((q[a]/M)*math.log(q[a]/M,2) for a in alpha)
        x=L; emitted=[]; rows=[]
        enc=list(enumerate(tokens,1))
        if not forward: enc=list(reversed(enc))
        for pos,s in enc:
            qq,cc=q[s],C[s]; before=x; cnt=0
            x_max=((L>>Mbits)<<8)*qq
            while x>=x_max:
                emitted.append(x&255); x>>=8; cnt+=1
            x=((x//qq)<<Mbits)+(x%qq)+cc
            rows.append([pos,s,qq,cc,before,cnt,x])
        x_final=x; E=len(emitted)
        if flush==0:
            B=8*E+(math.log(x_final,2) if x_final>0 else 0.0)
        else:
            B=float(8*(E+flush))
        inv=[None]*M
        for a in alpha:
            for i in range(C[a],C[a]+q[a]): inv[i]=a
        stack=list(emitted); xx=x_final; dec=[]; ok=True
        for step in range(N):
            slot=xx&(M-1); s=inv[slot]; dec.append(s)
            xx=q[s]*(xx>>Mbits)+(slot-C[s])
            while xx<L:
                if not stack: ok=False; break
                xx=(xx<<8)|stack.pop()
            if not ok: break
        expect=list(reversed(tokens)) if forward else list(tokens)
        decode_ok=bool(ok and dec==expect)
        emit_counts=[sum(1 for row in rows if row[5]==0),
                     sum(1 for row in rows if row[5]==1),
                     sum(1 for row in rows if row[5]>=2)]
        return dict(N=N,V=V,M=M,Mbits=Mbits,replaced=replaced,q=q,C=C,
                    cross=cross,Hq=Hq,x_final=x_final,E=E,B=B,
                    bpt=div(B,N),rows=rows,emitted=emitted,
                    decode_ok=decode_ok,decode_final=xx,
                    consumed=E-len(stack),emit_counts=emit_counts)
    def tans_full(tokens,L=None,alloc="primary",spread="mult",
                  alpha_order="asc",forward=False,end_state=None,
                  state_charge=None):
        tokens=list(tokens); N=len(tokens); fr=collections.Counter(tokens)
        V=len(fr)
        if V==0 or N==0:
            return dict(N=N,V=V,L=0,R=0,replaced=False,q={},C={},cross=0.0,
                        Hq=0.0,initial=0,E=0,B=0.0,bpt=0.0,rows=[],
                        emitted=[],decode_ok=True,decode_final=0,consumed=0,
                        slot_symbol=[],ranks=[],slots_of={},nb_slot=[],
                        nb_by_pos=[],emit_tot={},visits=[])
        if L is None:
            L=4096 if V<=4096 else 1<<math.ceil(math.log(2*V,2))
            replaced=False
        elif L<V:
            L=1<<math.ceil(math.log(2*V,2)); replaced=True
        else:
            replaced=False
        R=int(round(math.log(L,2)))
        if alpha_order=="freq":
            alpha=sorted(fr,key=lambda a:(-fr[a],a))
        else:
            alpha=sorted(fr)
        if alloc=="pure":
            raw={a:L*fr[a]/N for a in alpha}
            q={a:max(1,math.floor(raw[a])) for a in alpha}
            while sum(q.values())>L:
                cand=[a for a in alpha if q[a]>1]
                if not cand: break
                a=max(cand,key=lambda a:(q[a],a)); q[a]-=1
            order=sorted(alpha,key=lambda a:(-(raw[a]-math.floor(raw[a])),
                                             -fr[a],a))
            i=0
            while sum(q.values())<L:
                q[order[i%len(order)]]+=1; i+=1
        else:
            Rr=L-V; q={a:1 for a in alpha}
            raw={a:Rr*fr[a]/N for a in alpha}
            base={a:math.floor(raw[a]) for a in alpha}
            for a in alpha: q[a]+=base[a]
            rem=L-sum(q.values())
            order=sorted(alpha,key=lambda a:(-(raw[a]-base[a]),-fr[a],a))
            for a in order[:rem]: q[a]+=1
        C={}; c=0
        for a in alpha: C[a]=c; c+=q[a]
        cross=-sum((fr[a]/N)*math.log(q[a]/L,2) for a in alpha)
        Hq=-sum((q[a]/L)*math.log(q[a]/L,2) for a in alpha)
        def rank_of(s):
            if spread=="mult1": return s%L
            if spread=="mult1531": return (s*1531)%L
            if spread=="mult40503": return (s*40503)%L
            if spread=="bitrev":
                rr=0; x=s
                for _ in range(R):
                    rr=(rr<<1)|(x&1); x>>=1
                return rr
            return (s*2654435761)%L
        inv=[None]*L
        for a in alpha:
            for i in range(C[a],C[a]+q[a]): inv[i]=a
        ranks=[rank_of(s) for s in range(L)]
        slot_symbol=[inv[rk] for rk in ranks]
        slots_of={a:[] for a in alpha}
        for s,a in enumerate(slot_symbol): slots_of[a].append(s)
        nb_slot=[0]*L; j_slot=[0]*L; t_slot=[0]*L
        intervals={}
        for a in alpha:
            rows_a=[]
            for j,s in enumerate(slots_of[a]):
                t=q[a]+j; nb=R-(t.bit_length()-1)
                nb_slot[s]=nb; j_slot[s]=j; t_slot[s]=t
                rows_a.append((t<<nb,(t+1)<<nb,j,s,nb,t))
            intervals[a]=sorted(rows_a)
        end=L if end_state is None else end_state
        cur=end; emitted=[]; rows=[]
        enc=list(enumerate(tokens,1))
        if not forward: enc=list(reversed(enc))
        for pos,a in enc:
            before=cur; found=None
            for lo,hi,j,s,nb,t in intervals[a]:
                if lo<=cur<hi:
                    found=(j,s,nb,cur-lo); break
            j,s,nb,val=found
            emitted.append([nb,val]); cur=L+s
            rows.append([pos,a,q[a],j,s,nb,val,before,cur])
        initial=cur; E=sum(nb for nb,val in emitted)
        charge=R if state_charge is None else state_charge
        B=float(E+charge)
        stack=list(reversed(emitted)); xx=initial; dec=[]; visits=[xx]
        ok=True
        for step in range(N):
            s=xx-L
            if s<0 or s>=L: ok=False; break
            a=slot_symbol[s]; dec.append(a)
            nb=nb_slot[s]; t=t_slot[s]
            if step>=len(stack): ok=False; break
            nb2,val=stack[step]
            if nb2!=nb or val>=(1<<nb): ok=False; break
            xx=(t<<nb)+val; visits.append(xx)
        expect=list(reversed(tokens)) if forward else list(tokens)
        decode_ok=bool(ok and dec==expect and xx==end)
        nb_by_pos=[0]*N; emit_tot={a:0 for a in alpha}
        for row in rows:
            nb_by_pos[row[0]-1]=row[5]; emit_tot[row[1]]+=row[5]
        return dict(N=N,V=V,L=L,R=R,replaced=replaced,q=q,C=C,cross=cross,
                    Hq=Hq,initial=initial,E=E,B=B,bpt=div(B,N),rows=rows,
                    emitted=emitted,decode_ok=decode_ok,decode_final=xx,
                    consumed=E,slot_symbol=slot_symbol,ranks=ranks,
                    slots_of=slots_of,nb_slot=nb_slot,nb_by_pos=nb_by_pos,
                    emit_tot=emit_tot,visits=visits,alpha=alpha)
    _rans=rans_full(seq); rans_total=_rans["B"]; rans_bpt=_rans["bpt"]
    _tans=tans_full(seq); tans_total=_tans["B"]; tans_bpt=_tans["bpt"]
    def golomb_total(tokens):
        fr=collections.Counter(tokens)
        order=sorted(fr,key=lambda a:(-fr[a],a))
        rank={a:i for i,a in enumerate(order)}
        def gl(n,m):
            qq,rem=divmod(n,m)
            if m==1: return qq+1
            b=(m-1).bit_length(); cutoff=(1<<b)-m
            return qq+1+(b-1 if rem<cutoff else b)
        cand=[(sum(gl(rank[t],m) for t in tokens),m)
              for m in range(1,65)] if tokens else [(0,1)]
        B,m=min(cand)
        return B,m
    golomb_B,golomb_m=golomb_total(seq)
    golomb_bpt=div(golomb_B,total)
    def pm_lengths(fr,L,kind_desc=False,key_desc=False,init_desc=False):
        V=len(fr)
        if V==0: return {}
        if V==1: return {next(iter(fr)):1}
        def sym_item(a):
            return [fr[a],0,a,a,None]
        def skey(it):
            if it[1]==0:
                if key_desc:
                    return tuple(-ord(c) for c in it[2])
                return it[2]
            return it[2]
        def merge_sort(items):
            # symbols (kind0) key identifier (or desc), packages
            # (kind1) key creation seq; kind separates key types
            return sorted(items,key=lambda it:(it[0],
                -it[1] if kind_desc else it[1],
                (0,skey(it)) if it[1]==0 else (1,it[2])))
        symbols=[sym_item(a) for a in fr]
        if init_desc:
            q=sorted(symbols,key=lambda it:(-it[0],it[2]))
        elif key_desc:
            q=sorted(symbols,key=lambda it:(it[0],
                tuple(-ord(c) for c in it[2])))
        else:
            q=sorted(symbols,key=lambda it:(it[0],it[2]))
        for level in range(L,1,-1):
            packages=[]
            for i in range(0,len(q)-1,2):
                a,b=q[i],q[i+1]
                packages.append([a[0]+b[0],1,len(packages),None,(a,b)])
            q=merge_sort(symbols+packages)
        take=q[:2*V-2]
        lens={a:0 for a in fr}
        stack=list(take)
        while stack:
            it=stack.pop()
            if it[1]==0:
                lens[it[3]]+=1
            else:
                stack.append(it[4][0]); stack.append(it[4][1])
        return lens
    def canonical(lens):
        order=sorted(lens,key=lambda a:(lens[a],a))
        cw={}; code=0; prev=0
        for a in order:
            l=lens[a]
            code<<=(l-prev); prev=l
            cw[a]=format(code,f"0{l}b") if l>0 else ""
            code+=1
        return cw
    def pm_full(tokens,Lreq=10,kind_desc=False,key_desc=False,
                init_desc=False):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        feasible=(V<=2**Lreq) if V>0 else True
        L=Lreq if feasible else math.ceil(math.log(V,2))
        lens=pm_lengths(fr,L,kind_desc,key_desc,init_desc)
        B=sum(fr[a]*lens[a] for a in fr)
        cw=canonical(lens) if V>0 else {}
        kraft=sum(2.0**(-lens[a]) for a in fr) if V>0 else 0.0
        bits="".join(cw[t] for t in tokens)
        rev={c:a for a,c in cw.items()}
        dec=[]; pos=0; ok=True
        if V==1:
            # length-1 codeword "0"
            ok=all(bits[i]=="0" for i in range(len(bits)))
            dec=list(tokens) if ok else []
            pos=len(bits)
        else:
            while pos<len(bits):
                cur=""; found=None
                while pos<len(bits):
                    cur+=bits[pos]; pos+=1
                    if cur in rev:
                        found=rev[cur]; break
                    if len(cur)>max(lens.values(),default=0):
                        break
                if found is None:
                    ok=False; break
                dec.append(found)
        decode_ok=bool(ok and dec==tokens and pos==len(bits)==B)
        return dict(N=N,V=V,fr=fr,feasible=feasible,L=L,lens=lens,
                    B=B,bpt=div(B,N),cw=cw,kraft=kraft,
                    slack=1-kraft,decode_ok=decode_ok,consumed=pos)
    prim=pm_full(seq); B_pm=prim["B"]; bpt0=prim["bpt"]
    lenmap=prim["lens"]; cwmap=prim["cw"]; L_used=prim["L"]
    ranked_ids=sorted(freq,key=lambda a:(-freq[a],a))
    bottom_ids=sorted(freq,key=lambda a:(freq[a],a))
    dist_rows=[]
    for l in sorted(set(lenmap.values())):
        ids=[a for a in freq if lenmap[a]==l]
        toks=sum(freq[a] for a in ids)
        dist_rows.append([l,len(ids),r(div(len(ids),n)),toks,
                          r(div(toks,total))])
    def stats_u(vals):
        if not vals: return [0.0,0.0,0.0,0,0]
        return [r(mean(vals)),r(q(vals,0.5)),r(pstd(vals)),
                min(vals),max(vals)]
    def stats_w():
        if total==0: return [0.0,0.0,0.0,0,0]
        m=bpt0
        var=sum(freq[a]*(lenmap[a]-m)**2 for a in freq)/total
        cum=0; med=0
        for l in sorted(set(lenmap.values())):
            cum+=sum(freq[a] for a in freq if lenmap[a]==l)
            if cum>=total/2:
                med=l; break
        return [r(m),r(float(med)),r(math.sqrt(var)),
                min(lenmap.values()),max(lenmap.values())]
    def cap_row(target):
        ids=[a for a in freq if lenmap[a]==target]
        toks=sum(freq[a] for a in ids)
        return [len(ids),r(div(len(ids),n)),toks,r(div(toks,total))]
    def sym_row(a):
        return [a,freq[a],r(div(freq[a],total)),lenmap[a],cwmap[a],
                freq[a]*lenmap[a],r(div(freq[a]*lenmap[a],B_pm))]
    top10=[sym_row(a) for a in ranked_ids[:10]]
    bot10=[sym_row(a) for a in bottom_ids[:10]]
    def occ_row(i):
        t=seq[i]
        return [i+1,t,freq[t],lenmap[t],cwmap[t]]
    first10=[occ_row(i) for i in range(min(10,total))]
    last10=[occ_row(i) for i in range(max(0,total-10),total)]
    lengths_tok=[lenmap[t] for t in seq]
    ks=sorted({k for k in (1,2,4,8,16,32,64,128,256) if k<=total}
              | ({total} if total>0 else set()))
    prefix=[]; prev=None; cum=0; cum_at={}
    for i,ln in enumerate(lengths_tok,1):
        cum+=ln
        if i in ks: cum_at[i]=cum
    for k in ks:
        cur=[float(cum_at[k]),div(cum_at[k],k)]
        row=[k,cum_at[k],r(cur[1])]
        if prev is None: row+=[0.0]*4
        else:
            for a,bv in zip(cur,prev): row+=[r(a-bv),r(div(a,bv))]
        prefix.append(row); prev=cur
    limit_rows=[]; smallest_huff=None
    for L in (4,5,6,7,8,9,10,11,12,16):
        feas=(n<=2**L) if n>0 else True
        if not feas:
            limit_rows.append([L,False,0,0.0,0.0,0.0,0.0,0])
            continue
        vm=pm_full(seq,Lreq=L)
        capc=sum(1 for a in freq if vm["lens"][a]==L)
        limit_rows.append([L,True,vm["B"],r(vm["bpt"]),
                           r(vm["bpt"]-bpt0),r(div(vm["bpt"],bpt0)),
                           r(vm["slack"]),capc])
        if smallest_huff is None and vm["B"]==huff_total:
            smallest_huff=L
    limit_summary=[smallest_huff,B_pm-huff_total,
                   r(div(B_pm-huff_total,total))]
    shannon_total=sum(freq[a]*sh[a] for a in freq)
    comp_totals=[("huffman",float(huff_total)),
                 ("shannon-length",float(shannon_total)),
                 ("fixed",float(total*fixed)),("bytes8",float(8*total)),
                 ("arithmetic-ideal",Lideal),
                 ("arithmetic-terminated",Lterm),
                 ("golomb",float(golomb_B)),
                 ("tans",float(tans_total)),("rans",float(rans_total)),
                 ("dmc",float(dmc_total)),("repair",rep_total),
                 ("ctw",float(ctw_total)),("ppm",float(ppm_total)),
                 ("bwt-mtf",float(bwt_total)),("lz78",float(lz_bits))]
    comparisons=[[lab,r(tot),r(B_pm-tot),r(div(B_pm,tot)),
                  r(tot-B_pm)] for lab,tot in comp_totals]
    core=[r(H),r(Hbits),r(div(H,math.log(10))),r(math.exp(H)),
          r(div(H,lnV)),r(1-div(H,lnV)) if lnV>0 else 0.0,r(lnV-H),
          prim["feasible"],L_used,B_pm,r(bpt0),r(bpt0-Hbits),
          r(div(bpt0,Hbits)),r(div(Hbits,bpt0)),
          r(prim["kraft"]),r(prim["slack"]),dist_rows,
          stats_u(list(lenmap.values())),stats_w(),
          cap_row(L_used),cap_row(1),
          top10,bot10,first10,last10,prefix,
          prim["decode_ok"],prim["consumed"],
          limit_rows,limit_summary,comparisons]
    def variant_row(label,tokens,**kw):
        vm=pm_full(tokens,**kw)
        return [label,vm["N"],vm["V"],vm["L"],vm["B"],r(vm["bpt"]),
                vm["decode_ok"],r(vm["slack"]),
                r(vm["bpt"]-bpt0),r(div(vm["bpt"],bpt0))]
    variants=[]
    for L in (6,8,9,11,12,16):
        if n<=2**L:
            variants.append(variant_row(f"L-{L}",seq,Lreq=L))
    variants.append(variant_row("tie-packages-first",seq,
                                kind_desc=True))
    variants.append(variant_row("symbol-key-id-desc",seq,
                                key_desc=True))
    variants.append(variant_row("initial-f-desc",seq,init_desc=True))
    variants.append(variant_row("reversed",list(reversed(seq))))
    variants.append(variant_row("hapax-merged",
        [(chr(0)+"hapax" if freq[t]==1 else t) for t in seq]))
    variants.append(variant_row("hapax-removed",
                                [t for t in seq if freq[t]>=2]))
    variants.append(variant_row("dis-merged",
        [(chr(0)+"dis" if freq[t]<2 else t) for t in seq]))
    for cap in (2,5,10):
        seen_c=collections.Counter(); toks=[]
        for t in seq:
            seen_c[t]+=1
            toks.append(t if seen_c[t]<=cap else chr(0)+"overflow")
        variants.append(variant_row(f"cap-{cap}-overflow",toks))
    nv_rows=[]
    for lab,Nx in [("N-half",total/2),("N-double",2*total)]:
        val=div(B_pm,Nx)
        nv_rows.append([lab,r(val),r(val-bpt0),r(div(val,bpt0))])
    for lab,Vx in [("V=V1-fixed",V1),("V=V-V1-fixed",n-V1)]:
        tot=float(total*(math.ceil(math.log(Vx,2)) if Vx>1 else 0))
        nv_rows.append([lab,r(tot),r(tot-total*fixed),
                        r(div(tot,total*fixed))])
    sens=[variant_row("append-hapax",seq+[chr(0)+"a3_hapax"])]
    if V1>0:
        hap=sorted(v for v,f in freq.items() if f==1)[0]
        idx=seq.index(hap); rm=seq[:idx]+seq[idx+1:]
    else:
        rm=list(seq)
    sens.append(variant_row("remove-first-hapax",rm))
    pm_B=B_pm; pm_bpt=bpt0
    def gamma_cw(nn):
        fl=nn.bit_length()-1
        return "0"*fl+format(nn,f"0{fl+1}b")
    def delta_cw(nn):
        fl=nn.bit_length()-1
        return gamma_cw(fl+1)+(format(nn-(1<<fl),f"0{fl}b") if fl else "")
    def omega_cw(nn):
        if nn==1: return "0"
        groups=[]
        while nn>1:
            b=format(nn,"b"); groups.append(b); nn=len(b)-1
        return "".join(reversed(groups))+"0"
    def fib_cw(nn):
        fibs=[1,2]
        while fibs[-1]<=nn: fibs.append(fibs[-1]+fibs[-2])
        bits=[]; rem=nn
        for f in reversed(fibs[:-1]):
            if f<=rem: bits.append("1"); rem-=f
            else: bits.append("0")
        # bits high-to-low; reversed (F2 first) + terminating 1
        return "".join(reversed(bits))+"1"
    def unary_cw(nn): return "0"*(nn-1)+"1"
    CW={"delta":delta_cw,"gamma":gamma_cw,"omega":omega_cw,
        "fib":fib_cw,"unary":unary_cw}
    def decode_bits(bits,kind,rank2id):
        pos=0; out=[]
        while pos<len(bits):
            if kind=="gamma":
                z=0
                while pos<len(bits) and bits[pos]=="0": z+=1; pos+=1
                if pos>=len(bits): return out,pos,False
                pos+=1
                if pos+z>len(bits): return out,pos,False
                val=(1<<z)+(int(bits[pos:pos+z],2) if z else 0); pos+=z
            elif kind=="delta":
                z=0
                while pos<len(bits) and bits[pos]=="0": z+=1; pos+=1
                if pos>=len(bits): return out,pos,False
                pos+=1
                if pos+z>len(bits): return out,pos,False
                fl=(1<<z)+(int(bits[pos:pos+z],2) if z else 0)-1; pos+=z
                if pos+fl>len(bits): return out,pos,False
                val=(1<<fl)+(int(bits[pos:pos+fl],2) if fl else 0); pos+=fl
            else:  # omega
                val=1
                while True:
                    if pos>=len(bits): return out,pos,False
                    if bits[pos]=="0": pos+=1; break
                    take=val+1
                    if pos+take>len(bits): return out,pos,False
                    val=int(bits[pos:pos+take],2); pos+=take
            if val not in rank2id: return out,pos,False
            out.append(rank2id[val])
        return out,pos,True
    def elias_full(tokens,order="primary",shift=0):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        if order=="id-asc": ids=sorted(fr)
        elif order=="freq-asc": ids=sorted(fr,key=lambda a:(fr[a],a))
        elif order=="first-occ":
            seen=[]
            for t in tokens:
                if t not in seen: seen.append(t)
            ids=seen
        else: ids=sorted(fr,key=lambda a:(-fr[a],a))
        rank={a:i+1+shift for i,a in enumerate(ids)}
        totals={}; cws={}
        for kind,fn in CW.items():
            cw={a:fn(rank[a]) for a in fr}; cws[kind]=cw
            totals[kind]=sum(fr[a]*len(cw[a]) for a in fr)
        dec={}
        for kind in ("delta","gamma","omega"):
            bits="".join(cws[kind][t] for t in tokens)
            rank2id={rank[a]:a for a in fr}
            out,pos,ok=decode_bits(bits,kind,rank2id)
            dec[kind]=[bool(ok and out==tokens and pos==len(bits)==totals[kind]),pos]
        return dict(N=N,V=V,fr=fr,rank=rank,totals=totals,cws=cws,
                    B=totals["delta"],bpt=div(totals["delta"],N),
                    dec=dec,
                    bpts={k:div(v,N) for k,v in totals.items()})
    prim_e=elias_full(seq)
    B_elias=prim_e["B"]; bpt_e=prim_e["bpt"]
    rankmap=prim_e["rank"]
    ranked_ids=sorted(freq,key=lambda a:(-freq[a],a))
    bottom_ids=sorted(freq,key=lambda a:(freq[a],a))
    lenmap={a:len(prim_e["cws"]["delta"][a]) for a in freq}
    cwmap=prim_e["cws"]["delta"]
    dist_rows=[]
    for l in sorted(set(lenmap.values())):
        ids=[a for a in freq if lenmap[a]==l]
        toks=sum(freq[a] for a in ids)
        dist_rows.append([l,len(ids),r(div(len(ids),n)),toks,
                          r(div(toks,total))])
    def stats_u2(vals):
        if not vals: return [0.0,0.0,0.0,0,0]
        return [r(mean(vals)),r(q(vals,0.5)),r(pstd(vals)),
                min(vals),max(vals)]
    def stats_w2():
        if total==0: return [0.0,0.0,0.0,0,0]
        m=bpt_e
        var=sum(freq[a]*(lenmap[a]-m)**2 for a in freq)/total
        cum=0; med=0
        for l in sorted(set(lenmap.values())):
            cum+=sum(freq[a] for a in freq if lenmap[a]==l)
            if cum>=total/2:
                med=l; break
        return [r(m),r(float(med)),r(math.sqrt(var)),
                min(lenmap.values()),max(lenmap.values())]
    # unary-prefix vs suffix shares gamma/delta (token-weighted)
    g_pre=g_suf=d_pre=d_suf=0
    for a in freq:
        fl=rankmap[a].bit_length()-1
        g_pre+=freq[a]*(fl+1); g_suf+=freq[a]*fl
        d_pre+=freq[a]*len(gamma_cw(fl+1)); d_suf+=freq[a]*fl
    prefix_share=[g_pre,r(div(g_pre,prim_e["totals"]["gamma"])),
                  g_suf,r(div(g_suf,prim_e["totals"]["gamma"])),
                  d_pre,r(div(d_pre,B_elias)),
                  d_suf,r(div(d_suf,B_elias))]
    def sym_row_e(a):
        row=[a,freq[a],r(div(freq[a],total)),rankmap[a]]
        for kind in ("gamma","delta","omega","fib","unary"):
            cw=prim_e["cws"][kind][a]; row+=[cw,len(cw)]
        row+=[freq[a]*lenmap[a],r(div(freq[a]*lenmap[a],B_elias))]
        return row
    top10=[sym_row_e(a) for a in ranked_ids[:10]]
    bot10=[sym_row_e(a) for a in bottom_ids[:10]]
    def occ_row_e(i):
        t=seq[i]
        return [i+1,t,freq[t],rankmap[t],cwmap[t],lenmap[t]]
    first10=[occ_row_e(i) for i in range(min(10,total))]
    last10=[occ_row_e(i) for i in range(max(0,total-10),total)]
    lengths_tok=[lenmap[t] for t in seq]
    ks=sorted({k for k in (1,2,4,8,16,32,64,128,256) if k<=total}
              | ({total} if total>0 else set()))
    prefix=[]; prev=None; cum=0; cum_at={}
    for i,ln in enumerate(lengths_tok,1):
        cum+=ln
        if i in ks: cum_at[i]=cum
    for k in ks:
        cur=[float(cum_at[k]),div(cum_at[k],k)]
        row=[k,cum_at[k],r(cur[1])]
        if prev is None: row+=[0.0]*4
        else:
            for a,bv in zip(cur,prev): row+=[r(a-bv),r(div(a,bv))]
        prefix.append(row); prev=cur
    bands_r=[]
    for lo,hi in [(1,1),(2,3),(4,7),(8,15),(16,31),(32,63),
                  (64,127),(128,None)]:
        ids=[a for a in freq if rankmap[a]>=lo
             and (hi is None or rankmap[a]<=hi)]
        toks=sum(freq[a] for a in ids)
        bits=sum(freq[a]*lenmap[a] for a in ids)
        bands_r.append([lo,hi,len(ids),r(div(len(ids),n)),toks,
                        r(div(toks,total)),bits,r(div(bits,B_elias)),
                        r(div(toks,len(ids)))])
    smallest_rank=[]
    for l in sorted(set(lenmap.values())):
        smallest_rank.append([l,min(rankmap[a] for a in freq
                                    if lenmap[a]==l)])
    mean_rank_tok=div(sum(freq[a]*rankmap[a] for a in freq),total)
    mean_rank_typ=div(sum(rankmap.values()),n)
    geom=[r(mean_rank_tok),r(mean_rank_typ),
          r(div(1,mean_rank_tok))]
    kinds=["delta","gamma","omega","fib","unary"]
    pairwise=[]
    for i in range(len(kinds)):
        for j in range(i+1,len(kinds)):
            a,b=kinds[i],kinds[j]
            pairwise.append([a,b,
                r(prim_e["bpts"][a]-prim_e["bpts"][b]),
                r(div(prim_e["totals"][a],prim_e["totals"][b]))])
    best=min(kinds,key=lambda k:prim_e["totals"][k])
    shannon_total=sum(freq[a]*sh[a] for a in freq)
    comp_totals=[("package-merge",float(pm_B)),
                 ("golomb",float(golomb_B)),
                 ("huffman",float(huff_total)),
                 ("shannon-length",float(shannon_total)),
                 ("fixed",float(total*fixed)),("bytes8",float(8*total)),
                 ("arithmetic-ideal",Lideal),
                 ("arithmetic-terminated",Lterm),
                 ("tans",float(tans_total)),("rans",float(rans_total)),
                 ("dmc",float(dmc_total)),("repair",rep_total),
                 ("ctw",float(ctw_total)),("ppm",float(ppm_total)),
                 ("bwt-mtf",float(bwt_total)),("lz78",float(lz_bits))]
    comparisons=[[lab,r(tot),r(B_elias-tot),r(div(B_elias,tot)),
                  r(tot-B_elias)] for lab,tot in comp_totals]
    core=[r(H),r(Hbits),r(div(H,math.log(10))),r(math.exp(H)),
          r(div(H,lnV)),r(1-div(H,lnV)) if lnV>0 else 0.0,r(lnV-H),
          B_elias,r(bpt_e),
          prim_e["totals"]["gamma"],r(prim_e["bpts"]["gamma"]),
          prim_e["totals"]["omega"],r(prim_e["bpts"]["omega"]),
          prim_e["totals"]["fib"],r(prim_e["bpts"]["fib"]),
          prim_e["totals"]["unary"],r(prim_e["bpts"]["unary"]),
          r(bpt_e-Hbits),r(div(bpt_e,Hbits)),r(div(Hbits,bpt_e)),
          pairwise,best,dist_rows,
          stats_u2(list(lenmap.values())),stats_w2(),prefix_share,
          top10,bot10,first10,last10,prefix,
          [prim_e["dec"]["delta"],prim_e["dec"]["gamma"],
           prim_e["dec"]["omega"]],
          bands_r,smallest_rank,geom,comparisons]
    def variant_row_e(label,tokens,**kw):
        vm=elias_full(tokens,**kw)
        return [label,vm["N"],vm["V"],vm["B"],r(vm["bpt"]),
                r(vm["bpts"]["gamma"]),r(vm["bpts"]["omega"]),
                vm["dec"]["delta"][0],vm["dec"]["gamma"][0],
                vm["dec"]["omega"][0],
                r(vm["bpt"]-bpt_e),r(div(vm["bpt"],bpt_e))]
    variants=[
        variant_row_e("rank-id-asc",seq,order="id-asc"),
        variant_row_e("rank-freq-asc-id-asc",seq,order="freq-asc"),
        variant_row_e("zero-based-r-plus-1",seq,shift=0),
        variant_row_e("zero-based-r-plus-2",seq,shift=1),
        variant_row_e("first-occurrence",seq,order="first-occ"),
        variant_row_e("reversed",list(reversed(seq))),
        variant_row_e("hapax-merged",
            [(chr(0)+"hapax" if freq[t]==1 else t) for t in seq]),
        variant_row_e("hapax-removed",
            [t for t in seq if freq[t]>=2]),
        variant_row_e("dis-merged",
            [(chr(0)+"dis" if freq[t]<2 else t) for t in seq]),
    ]
    for cap in (2,5,10):
        seen_c=collections.Counter(); toks=[]
        for t in seq:
            seen_c[t]+=1
            toks.append(t if seen_c[t]<=cap else chr(0)+"overflow")
        variants.append(variant_row_e(f"cap-{cap}-overflow",toks))
    nv_rows=[]
    for lab,Nx in [("N-half",total/2),("N-double",2*total)]:
        val=div(B_elias,Nx)
        nv_rows.append([lab,r(val),r(val-bpt_e),r(div(val,bpt_e))])
    for lab,Vx in [("V=V1-fixed",V1),("V=V-V1-fixed",n-V1)]:
        tot=float(total*(math.ceil(math.log(Vx,2)) if Vx>1 else 0))
        nv_rows.append([lab,r(tot),r(tot-total*fixed),
                        r(div(tot,total*fixed))])
    sens=[variant_row_e("append-hapax",seq+[chr(0)+"a3_hapax"])]
    if V1>0:
        hap=sorted(v for v,f in freq.items() if f==1)[0]
        idx=seq.index(hap); rm=seq[:idx]+seq[idx+1:]
    else:
        rm=list(seq)
    sens.append(variant_row_e("remove-first-hapax",rm))
    # override primaries for spectrum/per-id/pairs_vs downstream
    B_pm=B_elias; bpt0=bpt_e
    # ---- identifier-adaptive-huffman primary (overrides elias) ----
    import bisect as _bisect
    def _ah_tree(counts, seen_list, V, nyt_present, nyt_weight,
                 init_alpha=None):
        # leaves: seen symbols (or all symbols if init_alpha) with
        # weight count (+init_alpha), plus NYT leaf index V.
        # heap key (weight,height,min-index NYT last,creation-seq);
        # creation-seq = symbol index for leaves, V for NYT, then
        # increasing for internal nodes (leaves before internal).
        heap=[]
        if init_alpha is not None:
            for i in range(V):
                heap.append((counts[i]+init_alpha,0,i,i,i,None,None))
        else:
            for i in seen_list:
                heap.append((float(counts[i]),0,i,i,i,None,None))
        if nyt_present:
            heap.append((float(nyt_weight),0,V,V,V,None,None))
        if not heap:
            return {}
        if len(heap)==1:
            return {heap[0][4]:""}
        heapq.heapify(heap); seqn=V+1
        while len(heap)>1:
            a=heapq.heappop(heap); b=heapq.heappop(heap)
            node=(a[0]+b[0],max(a[1],b[1])+1,min(a[2],b[2]),seqn,-1,a,b)
            seqn+=1; heapq.heappush(heap,node)
        paths={}; stack=[(heap[0],"")]
        while stack:
            node,p=stack.pop()
            if node[4]>=0:
                paths[node[4]]=p
            else:
                stack.append((node[6],p+"1"))
                stack.append((node[5],p+"0"))
        return paths
    def ah_full(tokens, nyt_weight=1.0, retain_nyt=False,
                index_order="id-asc", width_plus1=False,
                update_before=False, init_alpha=None):
        tokens=list(tokens); N=len(tokens)
        alpha=sorted(set(tokens)); V=len(alpha)
        idx={a:i for i,a in enumerate(alpha)}
        if index_order=="first-occ":
            order=[]
            for t in tokens:
                if t not in order: order.append(t)
        else:
            order=list(alpha)
        pos_in_order={a:i for i,a in enumerate(order)}
        if width_plus1:
            width=clog2(V+1)
        else:
            width=clog2(V)
        counts=[0]*V; seen_list=[]; records=[]; bits_parts=[]
        B=0; nyt_bits=0; fixed_bits=0; repeat_bits=0
        new_count=0; repeat_count=0
        first_pos={}; first_bits={}; attr={}
        for pos,tok in enumerate(tokens,1):
            x=idx[tok]; count_before=counts[x]
            is_new=(count_before==0)
            if update_before:
                counts[x]+=1
                if is_new: _bisect.insort(seen_list,x)
                nyt_present=(len(seen_list)<V)
                paths=_ah_tree(counts,seen_list,V,nyt_present,
                               nyt_weight)
                code=paths.get(x,"")
                kind="repeat"
            elif init_alpha is not None:
                nyt_present=(len(seen_list)<V) or retain_nyt
                paths=_ah_tree(counts,seen_list,V,nyt_present,
                               nyt_weight,init_alpha=init_alpha)
                code=paths.get(x,"")
                kind="new" if is_new else "repeat"
            elif is_new:
                nyt_present=True
                paths=_ah_tree(counts,seen_list,V,nyt_present,
                               nyt_weight)
                nyt_path=paths.get(V,"")
                fixed=(format(pos_in_order[tok],f"0{width}b")
                       if width>0 else "")
                code=nyt_path+fixed
                nyt_bits+=len(nyt_path); fixed_bits+=width
                kind="new"
            else:
                nyt_present=(len(seen_list)<V) or retain_nyt
                paths=_ah_tree(counts,seen_list,V,nyt_present,
                               nyt_weight)
                code=paths.get(x,"")
                repeat_bits+=len(code)
                kind="repeat"
            if init_alpha is not None or update_before:
                # split not pinned for these variants; attribute all
                # to repeat bucket for internal consistency
                repeat_bits+=len(code)
            if is_new:
                new_count+=1; first_pos[tok]=pos
                first_bits[tok]=len(code)
            else:
                repeat_count+=1
            B+=len(code); bits_parts.append(code)
            attr[tok]=attr.get(tok,0)+len(code)
            records.append([pos,tok,bool(not is_new),count_before,
                            code,len(code),B])
            if not update_before:
                if is_new: _bisect.insort(seen_list,x)
                counts[x]+=1
        bitstring="".join(bits_parts)
        # decode simulation (not applicable update-before: non-causal)
        if update_before:
            dec=[False,0]
        elif N==0:
            dec=[True,0]
        else:
            dcounts=[0]*V; dseen=[]; dpos=0; dout=[]; ok=True
            for _ in range(N):
                if init_alpha is not None:
                    nyt_present=(len(dseen)<V) or retain_nyt
                    paths=_ah_tree(dcounts,dseen,V,nyt_present,
                                   nyt_weight,init_alpha=init_alpha)
                else:
                    nyt_present=(len(dseen)<V) or retain_nyt
                    paths=_ah_tree(dcounts,dseen,V,nyt_present,
                                   nyt_weight)
                rev={p:s for s,p in paths.items()}
                cur=""
                while cur not in rev:
                    if dpos>=len(bitstring):
                        ok=False; break
                    cur+=bitstring[dpos]; dpos+=1
                    if len(cur)>64:
                        ok=False; break
                if not ok:
                    break
                sym=rev[cur]
                if sym==V:
                    if width>0:
                        if dpos+width>len(bitstring):
                            ok=False; break
                        ix=int(bitstring[dpos:dpos+width],2)
                        dpos+=width
                    else:
                        ix=0
                    if ix>=len(order):
                        ok=False; break
                    tok=order[ix]
                else:
                    tok=alpha[sym]
                dout.append(tok)
                xi=idx[tok]
                if dcounts[xi]==0: _bisect.insort(dseen,xi)
                dcounts[xi]+=1
            dec=[bool(ok and dout==tokens and dpos==len(bitstring)==B),
                 dpos]
        return dict(N=N,V=V,alpha=alpha,B=B,bpt=div(B,N),
                    records=records,bitstring=bitstring,dec=dec,
                    new_count=new_count,repeat_count=repeat_count,
                    nyt_bits=nyt_bits,fixed_bits=fixed_bits,
                    repeat_bits=repeat_bits,first_pos=first_pos,
                    first_bits=first_bits,attr=attr,width=width)
    def ah_total_fast(tokens):
        # primary-rule total only: depth of target leaf (NYT if new)
        # tracked through merges; exact same heap key as ah_full.
        alpha=sorted(set(tokens)); idx={a:i for i,a in enumerate(alpha)}
        V=len(alpha); width=clog2(V)
        counts=[0]*V; seen_list=[]; B=0
        hp=heapq.heappop; hpush=heapq.heappush; heapify=heapq.heapify
        for tok in tokens:
            x=idx[tok]; is_new=(counts[x]==0)
            target=V if is_new else x
            heap=[(counts[i],0,i,i,1 if i==target else 0,0)
                  for i in seen_list]
            if len(seen_list)<V:
                heap.append((1,0,V,V,1 if target==V else 0,0))
            if len(heap)<=1:
                d=0
            else:
                heapify(heap); seqn=V+1
                while len(heap)>1:
                    a=hp(heap); b=hp(heap)
                    cont=a[4] or b[4]
                    dep=((a[5] if a[4] else b[5])+1) if cont else 0
                    hpush(heap,(a[0]+b[0],max(a[1],b[1])+1,
                                a[2] if a[2]<b[2] else b[2],
                                seqn,cont,dep))
                    seqn+=1
                d=heap[0][5]
            B+=d+(width if is_new else 0)
            if is_new: _bisect.insort(seen_list,x)
            counts[x]+=1
        return B
    prim_ah=ah_full(seq)
    B_ah=prim_ah["B"]; bpt_ah=prim_ah["bpt"]
    attr_bits={a:prim_ah["attr"].get(a,0) for a in freq}
    first_pos_map={a:prim_ah["first_pos"].get(a,0) for a in freq}
    first_bits_map={a:prim_ah["first_bits"].get(a,0) for a in freq}
    ranked_ids=sorted(freq,key=lambda a:(-freq[a],a))
    bottom_ids=sorted(freq,key=lambda a:(freq[a],a))
    # final tree (all seen, NYT omitted)
    _alpha_sorted=sorted(freq); _aidx={a:i for i,a in enumerate(_alpha_sorted)}
    _fcounts=[freq[a] for a in _alpha_sorted]
    _fpaths=_ah_tree(_fcounts,list(range(n)),n,False,1.0) if n else {}
    final_path={a:_fpaths.get(_aidx[a],"") for a in freq}
    final_depth={a:len(final_path[a]) for a in freq}
    def sym_row_ah(a):
        return [a,freq[a],r(div(freq[a],total)),first_pos_map[a],
                first_bits_map[a],attr_bits[a],
                r(div(attr_bits[a],B_ah)),freq[a],
                final_path[a],final_depth[a]]
    top10=[sym_row_ah(a) for a in ranked_ids[:10]]
    bot10=[sym_row_ah(a) for a in bottom_ids[:10]]
    first10=prim_ah["records"][:10]
    last10=prim_ah["records"][-10:] if total else []
    lengths_tok=[rec[5] for rec in prim_ah["records"]]
    dist_c=collections.Counter(lengths_tok)
    length_dist=[[l,dist_c[l],r(div(dist_c[l],total))]
                 for l in sorted(dist_c)]
    emitted_stats=[r(mean(lengths_tok)),r(q(lengths_tok,0.5)),
                   r(pstd(lengths_tok)),
                   min(lengths_tok) if lengths_tok else 0,
                   max(lengths_tok) if lengths_tok else 0]
    ks=sorted({k for k in (1,2,4,8,16,32,64,128,256) if k<=total}
              | ({total} if total>0 else set()))
    prefix=[]; prev=None; cum=0; cum_at={}
    for i,ln in enumerate(lengths_tok,1):
        cum+=ln
        if i in ks: cum_at[i]=cum
    for k in ks:
        cur=[float(cum_at[k]),div(cum_at[k],k)]
        row=[k,cum_at[k],r(cur[1])]
        if prev is None: row+=[0.0]*4
        else:
            for a,bv in zip(cur,prev): row+=[r(a-bv),r(div(a,bv))]
        prefix.append(row); prev=cur
    # final-tree profile
    depths=[final_depth[a] for a in freq]
    wmean=div(sum(freq[a]*final_depth[a] for a in freq),total)
    kraft=sum(2.0**(-final_depth[a]) for a in freq) if freq else 0.0
    depth_dist=[]
    for d in sorted(set(depths)):
        ids=[a for a in freq if final_depth[a]==d]
        toks=sum(freq[a] for a in ids)
        depth_dist.append([d,len(ids),r(div(len(ids),n)),toks,
                           r(div(toks,total))])
    diffs=[abs(final_depth[a]-lengths[a]) for a in freq]
    if freq and pstd(depths)>0 and pstd([lengths[a] for a in freq])>0:
        md=mean(depths); ml=mean([lengths[a] for a in freq])
        corr=div(sum((final_depth[a]-md)*(lengths[a]-ml)
                     for a in freq)/len(freq),
                 pstd(depths)*pstd([lengths[a] for a in freq]))
    else:
        corr=0.0
    final_profile=[r(wmean),r(mean(depths)),
                   min(depths) if depths else 0,
                   max(depths) if depths else 0,
                   r(q(depths,0.5)),r(pstd(depths)),r(kraft),
                   depth_dist,r(mean(diffs)),
                   max(diffs) if diffs else 0,r(corr)]
    shannon_total=sum(freq[a]*sh[a] for a in freq)
    comp_totals=[("elias-delta",float(prim_e["totals"]["delta"])),
                 ("elias-gamma",float(prim_e["totals"]["gamma"])),
                 ("elias-omega",float(prim_e["totals"]["omega"])),
                 ("package-merge",float(pm_B)),
                 ("golomb",float(golomb_B)),
                 ("huffman",float(huff_total)),
                 ("shannon-length",float(shannon_total)),
                 ("fixed",float(total*fixed)),("bytes8",float(8*total)),
                 ("arithmetic-ideal",Lideal),
                 ("arithmetic-terminated",Lterm),
                 ("tans",float(tans_total)),("rans",float(rans_total)),
                 ("dmc",float(dmc_total)),("repair",rep_total),
                 ("ctw",float(ctw_total)),("ppm",float(ppm_total)),
                 ("bwt-mtf",float(bwt_total)),("lz78",float(lz_bits))]
    comparisons=[[lab,r(tot),r(B_ah-tot),r(div(B_ah,tot)),
                  r(tot-B_ah)] for lab,tot in comp_totals]
    split=[prim_ah["nyt_bits"],r(div(prim_ah["nyt_bits"],B_ah)),
           prim_ah["fixed_bits"],r(div(prim_ah["fixed_bits"],B_ah)),
           prim_ah["repeat_bits"],r(div(prim_ah["repeat_bits"],B_ah))]
    new_bits_total=prim_ah["nyt_bits"]+prim_ah["fixed_bits"]
    core=[r(H),r(Hbits),r(div(H,math.log(10))),r(math.exp(H)),
          r(div(H,lnV)),r(1-div(H,lnV)) if lnV>0 else 0.0,r(lnV-H),
          B_ah,r(bpt_ah),r(bpt_ah-Hbits),r(div(bpt_ah,Hbits)),
          r(div(Hbits,bpt_ah)),r(B_ah-total*Hbits),
          prim_ah["new_count"],prim_ah["repeat_count"],split,
          r(div(new_bits_total,prim_ah["new_count"])),
          r(div(prim_ah["repeat_bits"],prim_ah["repeat_count"])),
          length_dist,emitted_stats,top10,bot10,first10,last10,
          prefix,prim_ah["dec"],final_profile,comparisons]
    def variant_row_ah(label,tokens,**kw):
        vm=ah_full(tokens,**kw)
        return [label,vm["N"],vm["V"],vm["B"],r(vm["bpt"]),
                r(vm["bpt"]-bpt_ah),r(div(vm["bpt"],bpt_ah)),
                vm["dec"][0]]
    variants=[
        variant_row_ah("nyt-weight-0.5",seq,nyt_weight=0.5),
        variant_row_ah("nyt-weight-2",seq,nyt_weight=2.0),
        variant_row_ah("nyt-weight-4",seq,nyt_weight=4.0),
        variant_row_ah("nyt-retained",seq,retain_nyt=True),
        variant_row_ah("index-first-occurrence",seq,
                       index_order="first-occ"),
        variant_row_ah("width-ceil-log2-V-plus-1",seq,
                       width_plus1=True),
        variant_row_ah("update-before-coding-noncausal",seq,
                       update_before=True),
        variant_row_ah("init-alpha-0.5",seq,init_alpha=0.5),
        variant_row_ah("reversed",list(reversed(seq))),
        variant_row_ah("hapax-merged",
            [(chr(0)+"hapax" if freq[t]==1 else t) for t in seq]),
        variant_row_ah("hapax-removed",
                       [t for t in seq if freq[t]>=2]),
        variant_row_ah("dis-merged",
            [(chr(0)+"dis" if freq[t]<2 else t) for t in seq]),
    ]
    for cap in (2,5,10):
        seen_c=collections.Counter(); toks=[]
        for t in seq:
            seen_c[t]+=1
            toks.append(t if seen_c[t]<=cap else chr(0)+"overflow")
        variants.append(variant_row_ah(f"cap-{cap}-overflow",toks))
    nv_rows=[]
    for lab,Nx in [("N-half",total/2),("N-double",2*total)]:
        val=div(B_ah,Nx)
        nv_rows.append([lab,r(val),r(val-bpt_ah),r(div(val,bpt_ah))])
    for lab,Vx in [("V=V1-fixed",V1),("V=V-V1-fixed",n-V1)]:
        tot=float(total*(math.ceil(math.log(Vx,2)) if Vx>1 else 0))
        nv_rows.append([lab,r(tot),r(tot-total*fixed),
                        r(div(tot,total*fixed))])
    sens=[variant_row_ah("append-hapax",seq+[chr(0)+"a3_hapax"])]
    if V1>0:
        hap=sorted(v for v,f in freq.items() if f==1)[0]
        idx2=seq.index(hap); rm=seq[:idx2]+seq[idx2+1:]
    else:
        rm=list(seq)
    sens.append(variant_row_ah("remove-first-hapax",rm))
    # override primaries for spectrum/per-id/pairs_vs downstream
    B_pm=B_ah; bpt0=bpt_ah
    # ---- identifier-zstd primary (overrides brotli) ----
    import bisect as _bisect4
    def _lz77_total(tokens):
        tokens=list(tokens); N=len(tokens); V=len(set(tokens))
        lit=1+clog2(V); pair_pos={}
        for j in range(N-1):
            pair_pos.setdefault((tokens[j],tokens[j+1]),[]).append(j)
        B=0; i=0
        while i<N:
            best_ell=0
            if i>0 and i+1<N:
                cand=pair_pos.get((tokens[i],tokens[i+1]),[])
                lo=_bisect4.bisect_left(cand,max(0,i-64))
                hi=_bisect4.bisect_left(cand,i)
                maxell=min(16,N-i)
                for ci in range(hi-1,lo-1,-1):
                    s=cand[ci]; ell=2
                    while ell<maxell and tokens[i+ell]==tokens[s+ell]:
                        ell+=1
                    if ell>best_ell:
                        best_ell=ell
                        if best_ell>=maxell: break
            if best_ell>=2:
                B+=11; i+=best_ell
            else:
                B+=lit; i+=1
        return B
    def _lzss_total(tokens):
        return _lz77_total(tokens)
    def _lzw_total(tokens):
        tokens=list(tokens); N=len(tokens)
        if N==0: return 0
        init=sorted(set(tokens)); V=len(init)
        d={(a,):i for i,a in enumerate(init)}; next_code=V; B=0
        w=(tokens[0],)
        for c in tokens[1:]:
            if w+(c,) in d:
                w=w+(c,)
            else:
                B+=1 if V<=1 else max(1,clog2(next_code))
                d[w+(c,)]=next_code; next_code+=1; w=(c,)
        B+=1 if V<=1 else max(1,clog2(next_code))
        return B
    def _pm_lengths_alpha(alphabet,freqmap,L):
        alpha_index={s:i for i,s in enumerate(alphabet)}
        used=[s for s in alphabet if freqmap.get(s,0)>0]
        lens={s:0 for s in alphabet}
        if not used:
            return lens
        if len(used)==1:
            lens[used[0]]=1
            return lens
        symbols=[[freqmap[s],0,alpha_index[s],s,None] for s in used]
        symbols.sort(key=lambda it:(it[0],it[2]))
        q=list(symbols)
        for _level in range(L,1,-1):
            packages=[]
            for i in range(0,len(q)-1,2):
                a,b=q[i],q[i+1]
                packages.append([a[0]+b[0],1,len(packages),None,(a,b)])
            q=sorted(symbols+packages,
                     key=lambda it:(it[0],it[1],it[2]))
        take=q[:2*len(used)-2]
        stack=list(take)
        while stack:
            it=stack.pop()
            if it[1]==0:
                lens[it[3]]+=1
            else:
                stack.append(it[4][0]); stack.append(it[4][1])
        return lens
    def _canonical_alpha(alphabet,lens):
        alpha_index={s:i for i,s in enumerate(alphabet)}
        order=sorted([s for s in alphabet if lens.get(s,0)>0],
                     key=lambda s:(lens[s],alpha_index[s]))
        cw={}; code=0; prev=0
        for s in order:
            l=lens[s]
            code<<=(l-prev); prev=l
            cw[s]=format(code,"0%db"%l)
            code+=1
        return cw
    def _deflate_total(tokens):
        # DEFLATE comparator as previously pinned: W=64 Lmax=16
        # min-match 2 overlap, litlen alphabet V+16, dist 1..64,
        # package-merge max 15, header 3+4*((V+16)+64).
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        pair_pos={}
        for j in range(N-1):
            pair_pos.setdefault((tokens[j],tokens[j+1]),[]).append(j)
        parse=[]; i=0
        while i<N:
            best_ell=0; best_dist=0
            if i>0 and i+1<N:
                cand=pair_pos.get((tokens[i],tokens[i+1]),[])
                lo=_bisect4.bisect_left(cand,max(0,i-64))
                hi=_bisect4.bisect_left(cand,i)
                maxell=min(16,N-i)
                for ci in range(hi-1,lo-1,-1):
                    s=cand[ci]; ell=2
                    while ell<maxell and tokens[i+ell]==tokens[s+ell]:
                        ell+=1
                    if ell>best_ell:
                        best_ell=ell; best_dist=i-s
                        if best_ell>=maxell: break
            if best_ell>=2:
                parse.append(("match",(best_ell,best_dist))); i+=best_ell
            else:
                parse.append(("literal",tokens[i])); i+=1
        litlen_alpha=([("L",a) for a in sorted(fr)]
                      +[("len",l) for l in range(2,17)]+[("EOB",)])
        dist_alpha=list(range(1,65))
        ll_freq={s:0 for s in litlen_alpha}
        d_freq={d:0 for d in dist_alpha}
        for kind,val in parse:
            if kind=="literal": ll_freq[("L",val)]+=1
            else: ll_freq[("len",val[0])]+=1; d_freq[val[1]]+=1
        ll_freq[("EOB",)]=1
        ll_lens=_pm_lengths_alpha(litlen_alpha,ll_freq,15)
        d_lens=_pm_lengths_alpha(dist_alpha,d_freq,15)
        header=3+4*(len(litlen_alpha)+64)
        payload=ll_lens[("EOB",)]
        for kind,val in parse:
            if kind=="literal": payload+=ll_lens[("L",val)]
            else: payload+=ll_lens[("len",val[0])]+d_lens[val[1]]
        return header+payload
    def _ctx_of(prev,first_literal,pos,mode):
        if mode=="single":
            return 0
        if mode=="two":
            if first_literal: return 0
            return 1 if (prev.startswith("_")
                         or prev[:1].isupper()) else 2
        if first_literal:
            base=0
        elif prev.startswith("_"):
            base=1
        elif prev[:1].isupper():
            base=2
        else:
            base=3
        if mode=="eight":
            return 2*base+(pos%2)
        return base
    def _brotli_encode(tokens,W=128,Lmax=24,min_match=2,overlap=True,
                       lazy=False,tie_largest=False,ctx_mode="primary",
                       ring_size=4,entry_width=4,header_mode="primary",
                       max_len=15,no_matches=False,collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        pair_pos={}
        for j in range(N-1):
            pair_pos.setdefault((tokens[j],tokens[j+1]),[]).append(j)
        def best_match(i):
            if i<=0 or i>=N or i+1>=N: return (0,0)
            cand=pair_pos.get((tokens[i],tokens[i+1]),[])
            lo=_bisect4.bisect_left(cand,max(0,i-W))
            hi=_bisect4.bisect_left(cand,i)
            maxell=min(Lmax,N-i)
            best_ell=0; best_dist=0
            rng=(range(lo,hi) if tie_largest else range(hi-1,lo-1,-1))
            for ci in rng:
                s=cand[ci]; dist=i-s
                cap=maxell if overlap else min(maxell,dist)
                if cap<2: continue
                ell=2
                while ell<cap and tokens[i+ell]==tokens[s+ell]:
                    ell+=1
                if ell>best_ell:
                    best_ell=ell; best_dist=dist
                    if best_ell>=maxell and not tie_largest: break
            return (best_ell,best_dist)
        parse=[]; i=0
        while i<N:
            ell,dist=(0,0) if no_matches else best_match(i)
            take=ell>=min_match
            if take and lazy and i+1<N:
                nell,_nd=best_match(i+1)
                if nell>=min_match and nell>=ell+1:
                    take=False
            if take:
                parse.append((i,"match",(ell,dist),ell)); i+=ell
            else:
                parse.append((i,"literal",tokens[i],1)); i+=1
        # group into insert-and-copy commands
        commands=[]; pending=[]
        for st,kind,val,span in parse:
            if kind=="literal":
                pending.append((st,val))
            else:
                commands.append(dict(start=(pending[0][0] if pending
                                            else st),
                                     literals=list(pending),
                                     copy=(val[0],val[1]),
                                     copy_start=st))
                pending=[]
        if pending:
            commands.append(dict(start=pending[0][0],
                                 literals=list(pending),
                                 copy=None,copy_start=None))
        nctx={"primary":4,"single":1,"two":3,"eight":8}[ctx_mode]
        lit_ids=sorted(fr)
        lit_alpha=lit_ids
        lit_freq=[{a:0 for a in lit_alpha} for _ in range(nctx)]
        first_lit=True
        for cmd in commands:
            cmd["ctxs"]=[]
            for pos,a in cmd["literals"]:
                prev=tokens[pos-1] if pos>0 else ""
                ctx=_ctx_of(prev,first_lit,pos,ctx_mode)
                first_lit=False
                cmd["ctxs"].append(ctx)
                lit_freq[ctx][a]+=1
        pairs=sorted({(len(c["literals"]),
                       c["copy"][0] if c["copy"] else 0)
                      for c in commands})
        cmd_alpha=[("cmd",p[0],p[1]) for p in pairs]+[("EOB",)]
        cmd_freq={s:0 for s in cmd_alpha}
        for c in commands:
            cmd_freq[("cmd",len(c["literals"]),
                      c["copy"][0] if c["copy"] else 0)]+=1
        cmd_freq[("EOB",)]=1
        dist_alpha=([("S",k) for k in range(ring_size)]
                    +[("D",d) for d in range(1,W+1)])
        dist_freq={s:0 for s in dist_alpha}
        ring=[]; ring_hist=[]
        for c in commands:
            if c["copy"] is None:
                c["dist_sym"]=None; continue
            D=c["copy"][1]
            if D in ring:
                sym=("S",ring.index(D))
            else:
                sym=("D",D)
            c["dist_sym"]=sym
            dist_freq[sym]+=1
            ring=[D]+[x for x in ring if x!=D]
            ring=ring[:ring_size] if ring_size>0 else []
            ring_hist.append(list(ring))
        lit_lens=[_pm_lengths_alpha(lit_alpha,lit_freq[ctx],max_len)
                  for ctx in range(nctx)]
        cmd_lens=_pm_lengths_alpha(cmd_alpha,cmd_freq,max_len)
        dist_lens=_pm_lengths_alpha(dist_alpha,dist_freq,max_len)
        if header_mode=="none":
            header=0
        else:
            header=(6+2+entry_width*(nctx*V+len(cmd_alpha)
                                     +len(dist_alpha))
                    +10*(len(cmd_alpha)-1))
        cmds_out=[]; payload=0
        for idx,c in enumerate(commands):
            I=len(c["literals"])
            L=c["copy"][0] if c["copy"] else 0
            D=c["copy"][1] if c["copy"] else 0
            cmd_charge=cmd_lens[("cmd",I,L)]
            dist_charge=(dist_lens[c["dist_sym"]]
                         if c["dist_sym"] is not None else 0)
            lit_charge=sum(lit_lens[ctx][a]
                           for ctx,(_p,a) in zip(c["ctxs"],
                                                 c["literals"]))
            charge=cmd_charge+dist_charge+lit_charge
            payload+=charge
            if collect:
                cmds_out.append([idx+1,c["start"]+1,I,L,D,
                                 list(c["ctxs"]),cmd_charge,
                                 dist_charge,lit_charge,charge,
                                 payload])
        eob_len=cmd_lens[("EOB",)]
        payload+=eob_len
        B=header+payload
        dec_ok=True; covered=0; consumed=payload
        if collect:
            cw_cmd=_canonical_alpha(cmd_alpha,cmd_lens)
            cw_dist=_canonical_alpha(dist_alpha,dist_lens)
            cw_lit=[_canonical_alpha(lit_alpha,lit_lens[ctx])
                    for ctx in range(nctx)]
            bits=[]
            for c in commands:
                I=len(c["literals"])
                L=c["copy"][0] if c["copy"] else 0
                bits.append(cw_cmd[("cmd",I,L)])
                for ctx,(_p,a) in zip(c["ctxs"],c["literals"]):
                    bits.append(cw_lit[ctx][a])
                if c["dist_sym"] is not None:
                    bits.append(cw_dist[c["dist_sym"]])
            bits.append(cw_cmd[("EOB",)])
            bitstr="".join(bits)
            rev_cmd={c:s for s,c in cw_cmd.items()}
            rev_dist={c:s for s,c in cw_dist.items()}
            rev_lit=[{c:s for s,c in cw.items()} for cw in cw_lit]
            max_cmd=max(cmd_lens.values(),default=0)
            max_dist=max(dist_lens.values(),default=0)
            max_lit=[max(ll.values(),default=0) for ll in lit_lens]
            out=[]; pos=0; seen_eob=False; dec_first_lit=True
            dec_ring=[]
            def read_code(rev,maxl):
                nonlocal pos
                cur=""
                while pos<len(bitstr):
                    cur+=bitstr[pos]; pos+=1
                    if cur in rev:
                        return rev[cur]
                    if len(cur)>maxl:
                        return None
                return None
            while pos<len(bitstr):
                sym=read_code(rev_cmd,max_cmd)
                if sym is None:
                    dec_ok=False; break
                if sym[0]=="EOB":
                    seen_eob=True; break
                I,L=sym[1],sym[2]
                ok=True
                for _ in range(I):
                    prev=out[-1] if out else ""
                    ctx=_ctx_of(prev,dec_first_lit,len(out),ctx_mode)
                    dec_first_lit=False
                    a=read_code(rev_lit[ctx],max_lit[ctx])
                    if a is None:
                        ok=False; break
                    out.append(a); covered+=1
                if not ok:
                    dec_ok=False; break
                if L>0:
                    dsym=read_code(rev_dist,max_dist)
                    if dsym is None:
                        dec_ok=False; break
                    if dsym[0]=="S":
                        if dsym[1]>=len(dec_ring):
                            dec_ok=False; break
                        D=dec_ring[dsym[1]]
                    else:
                        D=dsym[1]
                    if D>len(out):
                        dec_ok=False; break
                    for _ in range(L):
                        out.append(out[-D]); covered+=1
                    dec_ring=[D]+[x for x in dec_ring if x!=D]
                    dec_ring=(dec_ring[:ring_size]
                              if ring_size>0 else [])
            consumed=pos
            dec_ok=bool(dec_ok and seen_eob and out==tokens
                        and covered==N
                        and consumed==payload==len(bitstr))
        attr={}; tok_contains={}; match_cov={}
        lit_counts=collections.Counter()
        ctx_counts=collections.Counter()
        if collect:
            for c in commands:
                span=[]
                for (p,a),ctx in zip(c["literals"],c["ctxs"]):
                    lit_counts[a]+=1; ctx_counts[ctx]+=1
                    span.append(a)
                    cl=lit_lens[ctx][a]
                    attr[a]=attr.get(a,0.0)+cl
                if c["copy"] is not None:
                    L,D=c["copy"]
                    cspan=tokens[c["copy_start"]:c["copy_start"]+L]
                    span+=cspan
                    share=(cmd_lens[("cmd",len(c["literals"]),L)]
                           +dist_lens[c["dist_sym"]])/L
                    for a in cspan:
                        match_cov[a]=match_cov.get(a,0)+1
                        attr[a]=attr.get(a,0.0)+share
                for a in set(span):
                    tok_contains[a]=tok_contains.get(a,0)+1
        n_copy=sum(1 for c in commands if c["copy"] is not None)
        n_lit=sum(len(c["literals"]) for c in commands)
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,commands=cmds_out,
                    raw_commands=commands,parse=parse,
                    dec_ok=dec_ok,covered=covered,consumed=consumed,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    ctx_counts=ctx_counts,nctx=nctx,
                    n_cmd=len(commands),n_lit=n_lit,n_copy=n_copy,
                    lit_alpha=lit_alpha,lit_freq=lit_freq,
                    lit_lens=lit_lens,cmd_alpha=cmd_alpha,
                    cmd_freq=cmd_freq,cmd_lens=cmd_lens,
                    dist_alpha=dist_alpha,dist_freq=dist_freq,
                    dist_lens=dist_lens,eob_len=eob_len,
                    ring=ring,ring_hist=ring_hist)
    def brotli_total_fast(tokens):
        return _brotli_encode(tokens,collect=False)["B"]
    def _fse_literals(lit_tokens,alpha,L):
        # tANS/FSE as previously pinned: q_i>=1, remaining L-V slots
        # by largest remainder of (L-V)*lf_i/Nlit (ties: larger lf,
        # then identifier asc); C_i cumulative in alpha order; slot s
        # rank r=(s*2654435761)%L, symbol whose [C,C+q) holds r;
        # encode reverse from state L, renorm bits nb=R-floor(log2 t),
        # t=q_i+j; literal bits=E+R final-state bits.
        lf={a:0 for a in alpha}
        for a in lit_tokens: lf[a]+=1
        V=len(alpha); Nlit=len(lit_tokens)
        R=int(round(math.log(L,2))) if L>1 else 0
        if V==0:
            return dict(q={},C={},lf=lf,E=0,bits=0,nb_by_pos=[],
                        decode_ok=True,initial=L,final=L,cross=0.0)
        Rr=L-V; q={a:1 for a in alpha}
        if Nlit>0:
            raw={a:Rr*lf[a]/Nlit for a in alpha}
            base={a:math.floor(raw[a]) for a in alpha}
            for a in alpha: q[a]+=base[a]
            rem=L-sum(q.values())
            order=sorted(alpha,key=lambda a:(-(raw[a]-base[a]),-lf[a],a))
            for a in order[:rem]: q[a]+=1
        else:
            i=0
            while sum(q.values())<L:
                q[alpha[i%V]]+=1; i+=1
        C={}; c=0
        for a in alpha: C[a]=c; c+=q[a]
        cross=(div(-sum(lf[a]*math.log(q[a]/L,2) for a in alpha
                        if lf[a]>0),Nlit) if Nlit else 0.0)
        inv=[None]*L
        for a in alpha:
            for i in range(C[a],C[a]+q[a]): inv[i]=a
        slot_symbol=[inv[(s*2654435761)%L] for s in range(L)]
        slots_of={a:[] for a in alpha}
        for s,a in enumerate(slot_symbol): slots_of[a].append(s)
        nb_slot=[0]*L; t_slot=[0]*L; intervals={}
        for a in alpha:
            rows_a=[]
            for j,s in enumerate(slots_of[a]):
                t=q[a]+j; nb=R-(t.bit_length()-1)
                nb_slot[s]=nb; t_slot[s]=t
                rows_a.append((t<<nb,(t+1)<<nb,j,s,nb))
            intervals[a]=sorted(rows_a)
        cur=L; emitted=[]; nb_by_pos=[0]*Nlit
        for pos in range(Nlit-1,-1,-1):
            a=lit_tokens[pos]; found=None
            for lo,hi,j,s,nb in intervals[a]:
                if lo<=cur<hi:
                    found=(s,nb,cur-lo); break
            s,nb,val=found
            emitted.append((nb,val)); nb_by_pos[pos]=nb; cur=L+s
        initial=cur; E=sum(nb for nb,_v in emitted)
        stack=list(reversed(emitted)); xx=initial; dec=[]; ok=True
        for step in range(Nlit):
            s=xx-L
            if s<0 or s>=L: ok=False; break
            dec.append(slot_symbol[s])
            nb=nb_slot[s]
            if step>=len(stack): ok=False; break
            nb2,val=stack[step]
            if nb2!=nb or val>=(1<<nb): ok=False; break
            xx=(t_slot[s]<<nb)+val
        decode_ok=bool(ok and dec==list(lit_tokens) and xx==L)
        bits=(E+R) if Nlit>0 else 0
        return dict(q=q,C=C,lf=lf,E=E,bits=bits,nb_by_pos=nb_by_pos,
                    decode_ok=decode_ok,initial=initial,final=xx,
                    cross=cross)
    def _zstd_encode(tokens,W=128,Lmax=24,min_match=3,overlap=True,
                     lazy=False,tie_largest=False,ring_size=3,
                     fse_L=4096,lit_mode="fse",entry_width=4,
                     header_mode="primary",max_len=15,
                     no_matches=False,collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        pair_pos={}
        for j in range(N-1):
            pair_pos.setdefault((tokens[j],tokens[j+1]),[]).append(j)
        def best_match(i):
            if i<=0 or i>=N or i+1>=N: return (0,0)
            cand=pair_pos.get((tokens[i],tokens[i+1]),[])
            lo=_bisect4.bisect_left(cand,max(0,i-W))
            hi=_bisect4.bisect_left(cand,i)
            maxell=min(Lmax,N-i)
            best_ell=0; best_dist=0
            rng=(range(lo,hi) if tie_largest else range(hi-1,lo-1,-1))
            for ci in rng:
                s=cand[ci]; dist=i-s
                cap=maxell if overlap else min(maxell,dist)
                if cap<2: continue
                ell=2
                while ell<cap and tokens[i+ell]==tokens[s+ell]:
                    ell+=1
                if ell>best_ell:
                    best_ell=ell; best_dist=dist
                    if best_ell>=maxell and not tie_largest: break
            return (best_ell,best_dist)
        parse=[]; i=0
        while i<N:
            ell,dist=(0,0) if no_matches else best_match(i)
            take=ell>=min_match
            if take and lazy and i+1<N:
                nell,_nd=best_match(i+1)
                if nell>=min_match and nell>=ell+1:
                    take=False
            if take:
                parse.append((i,"match",(ell,dist),ell)); i+=ell
            else:
                parse.append((i,"literal",tokens[i],1)); i+=1
        seqs=[]; pending=[]
        for st,kind,val,span in parse:
            if kind=="literal":
                pending.append((st,val))
            else:
                seqs.append(dict(start=(pending[0][0] if pending
                                        else st),
                                 literals=list(pending),
                                 match=(val[0],val[1]),
                                 match_start=st))
                pending=[]
        if pending:
            seqs.append(dict(start=pending[0][0],
                             literals=list(pending),
                             match=None,match_start=None))
        lit_tokens=[a for s in seqs for _p,a in s["literals"]]
        alpha=sorted(fr)
        fse=_fse_literals(lit_tokens,alpha,fse_L)
        lit_lens_huff=_pm_lengths_alpha(alpha,fse["lf"],max_len)
        if lit_mode=="huffman":
            lit_bits=sum(lit_lens_huff[a] for a in lit_tokens)
            nb_by_pos=[lit_lens_huff[a] for a in lit_tokens]
        else:
            lit_bits=fse["bits"]; nb_by_pos=fse["nb_by_pos"]
        # per-sequence literal renorm charge
        k=0
        for s in seqs:
            s["lit_charge"]=sum(nb_by_pos[k:k+len(s["literals"])])
            k+=len(s["literals"])
        ll_vals=sorted({len(s["literals"]) for s in seqs})
        ll_alpha=[("LL",v) for v in ll_vals]+[("EOB",)]
        ml_vals=sorted({s["match"][0] for s in seqs
                        if s["match"] is not None})
        ml_alpha=[("ML",v) for v in ml_vals]
        ring=[]; ring_hist=[]
        for s in seqs:
            if s["match"] is None:
                s["of_sym"]=None; continue
            D=s["match"][1]
            if ring_size>0 and D in ring:
                sym=("R",ring.index(D)+1)
            else:
                sym=("OF",D)
            s["of_sym"]=sym
            ring=[D]+[x for x in ring if x!=D]
            ring=ring[:ring_size] if ring_size>0 else []
            ring_hist.append(list(ring))
        explicit_vals=sorted({s["of_sym"][1] for s in seqs
                              if s["of_sym"] is not None
                              and s["of_sym"][0]=="OF"})
        of_alpha=([("R",j+1) for j in range(ring_size)]
                  +[("OF",d) for d in explicit_vals])
        ll_freq={s:0 for s in ll_alpha}
        ml_freq={s:0 for s in ml_alpha}
        of_freq={s:0 for s in of_alpha}
        for s in seqs:
            ll_freq[("LL",len(s["literals"]))]+=1
            if s["match"] is not None:
                ml_freq[("ML",s["match"][0])]+=1
                of_freq[s["of_sym"]]+=1
        ll_freq[("EOB",)]=1
        ll_lens=_pm_lengths_alpha(ll_alpha,ll_freq,max_len)
        ml_lens=_pm_lengths_alpha(ml_alpha,ml_freq,max_len)
        of_lens=_pm_lengths_alpha(of_alpha,of_freq,max_len)
        if header_mode=="none":
            header=0
        else:
            header=(8+entry_width*(V+len(ll_alpha)+len(ml_alpha)
                                   +len(of_alpha))
                    +6*(len(ll_alpha)+len(ml_alpha))
                    +8*len(explicit_vals))
        seqs_out=[]; seq_payload=0
        for idx,s in enumerate(seqs):
            LL=len(s["literals"])
            ML=s["match"][0] if s["match"] else 0
            OF=s["match"][1] if s["match"] else 0
            ll_c=ll_lens[("LL",LL)]
            ml_c=ml_lens[("ML",ML)] if s["match"] else 0
            of_c=of_lens[s["of_sym"]] if s["match"] else 0
            seq_charge=ll_c+ml_c+of_c
            charge=seq_charge+s["lit_charge"]
            seq_payload+=charge
            s["seq_charge"]=seq_charge; s["charge"]=charge
            if collect:
                seqs_out.append([idx+1,s["start"]+1,LL,ML,OF,
                                 [ll_c,ml_c,of_c,s["lit_charge"],
                                  charge],
                                 seq_payload])
        eob_len=ll_lens[("EOB",)]
        final_bits=(int(round(math.log(fse_L,2)))
                    if lit_mode=="fse" and lit_tokens else 0)
        payload=seq_payload+final_bits+eob_len
        B=header+payload
        dec_ok=True; covered=0; consumed=payload
        if collect:
            # sequence Huffman bitstring decode
            cw_ll=_canonical_alpha(ll_alpha,ll_lens)
            cw_ml=_canonical_alpha(ml_alpha,ml_lens)
            cw_of=_canonical_alpha(of_alpha,of_lens)
            bits=[]
            for s in seqs:
                bits.append(cw_ll[("LL",len(s["literals"]))])
                if s["match"] is not None:
                    bits.append(cw_ml[("ML",s["match"][0])])
                    bits.append(cw_of[s["of_sym"]])
            bits.append(cw_ll[("EOB",)])
            bitstr="".join(bits)
            rev_ll={c:s for s,c in cw_ll.items()}
            rev_ml={c:s for s,c in cw_ml.items()}
            rev_of={c:s for s,c in cw_of.items()}
            max_ll=max(ll_lens.values(),default=0)
            max_ml=max(ml_lens.values(),default=0)
            max_of=max(of_lens.values(),default=0)
            # literal decode
            if lit_mode=="huffman":
                cw_lit=_canonical_alpha(alpha,lit_lens_huff)
                lit_bitstr="".join(cw_lit[a] for a in lit_tokens)
                rev_lit={c:s for s,c in cw_lit.items()}
                max_lit=max(lit_lens_huff.values(),default=0)
                dec_lits=[]; p2=0
                while p2<len(lit_bitstr):
                    cur=""
                    while p2<len(lit_bitstr):
                        cur+=lit_bitstr[p2]; p2+=1
                        if cur in rev_lit:
                            dec_lits.append(rev_lit[cur]); break
                        if len(cur)>max_lit:
                            dec_lits.append(None); break
                lit_ok=(dec_lits==lit_tokens
                        and p2==len(lit_bitstr)==lit_bits)
            else:
                lit_ok=fse["decode_ok"]
            out=[]; pos=0; seen_eob=False; dec_ring=[]
            lit_idx=0
            def read_code(rev,maxl):
                nonlocal pos
                cur=""
                while pos<len(bitstr):
                    cur+=bitstr[pos]; pos+=1
                    if cur in rev:
                        return rev[cur]
                    if len(cur)>maxl:
                        return None
                return None
            while pos<len(bitstr):
                sym=read_code(rev_ll,max_ll)
                if sym is None:
                    dec_ok=False; break
                if sym[0]=="EOB":
                    seen_eob=True; break
                LL=sym[1]
                for _ in range(LL):
                    if lit_idx>=len(lit_tokens):
                        dec_ok=False; break
                    out.append(lit_tokens[lit_idx]); lit_idx+=1
                    covered+=1
                if not dec_ok: break
                # match present iff not final tail: determined by
                # remaining sequences; use original structure count
                # via position: a sequence has a match unless it is
                # the literals-only tail (last, covering to N).
                if len(out)>=N:
                    continue
                msym=read_code(rev_ml,max_ml)
                osym=read_code(rev_of,max_of)
                if msym is None or osym is None:
                    dec_ok=False; break
                ML=msym[1]
                if osym[0]=="R":
                    if osym[1]-1>=len(dec_ring):
                        dec_ok=False; break
                    D=dec_ring[osym[1]-1]
                else:
                    D=osym[1]
                if D>len(out) or D<=0:
                    dec_ok=False; break
                for _ in range(ML):
                    out.append(out[-D]); covered+=1
                dec_ring=[D]+[x for x in dec_ring if x!=D]
                dec_ring=(dec_ring[:ring_size]
                          if ring_size>0 else [])
            consumed=pos+lit_bits
            dec_ok=bool(dec_ok and lit_ok and seen_eob
                        and out==tokens and covered==N
                        and lit_idx==len(lit_tokens)
                        and pos==len(bitstr)
                        and consumed==payload)
        attr={}; tok_contains={}; match_cov={}
        lit_counts=collections.Counter(lit_tokens)
        if collect:
            for s in seqs:
                span=[]
                # literal charges: renorm nb per literal
                span+=[a for _p,a in s["literals"]]
                if s["match"] is not None:
                    ML,D=s["match"]
                    cspan=tokens[s["match_start"]:s["match_start"]+ML]
                    span+=cspan
                    share=s["seq_charge"]/ML
                    for a in cspan:
                        match_cov[a]=match_cov.get(a,0)+1
                        attr[a]=attr.get(a,0.0)+share
                for a in set(span):
                    tok_contains[a]=tok_contains.get(a,0)+1
            k=0
            for s in seqs:
                for _p,a in s["literals"]:
                    attr[a]=attr.get(a,0.0)+nb_by_pos[k]; k+=1
        n_match=sum(1 for s in seqs if s["match"] is not None)
        n_lit=len(lit_tokens)
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,seqs=seqs_out,raw_seqs=seqs,
                    parse=parse,dec_ok=dec_ok,covered=covered,
                    consumed=consumed,attr=attr,
                    tok_contains=tok_contains,match_cov=match_cov,
                    lit_counts=lit_counts,n_seq=len(seqs),
                    n_lit=n_lit,n_match=n_match,alpha=alpha,
                    fse=fse,lit_bits=lit_bits,lit_lens_huff=lit_lens_huff,
                    ll_alpha=ll_alpha,ll_freq=ll_freq,ll_lens=ll_lens,
                    ml_alpha=ml_alpha,ml_freq=ml_freq,ml_lens=ml_lens,
                    of_alpha=of_alpha,of_freq=of_freq,of_lens=of_lens,
                    eob_len=eob_len,final_bits=final_bits,
                    explicit_vals=explicit_vals,
                    ring=ring,ring_hist=ring_hist)
    def zstd_total_fast(tokens):
        return _zstd_encode(tokens,collect=False)["B"]
    def _lz4_encode(tokens,W=256,Lmax=64,min_match=4,overlap=True,
                    lazy=False,tie_largest=False,offset_width=16,
                    lit_mode="fixed",token_bits=8,
                    header_mode="full",no_matches=False,collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        pair_pos={}
        for j in range(N-1):
            pair_pos.setdefault((tokens[j],tokens[j+1]),[]).append(j)
        def best_match(i):
            if i<=0 or i>=N or i+1>=N: return (0,0)
            cand=pair_pos.get((tokens[i],tokens[i+1]),[])
            lo=_bisect4.bisect_left(cand,max(0,i-W))
            hi=_bisect4.bisect_left(cand,i)
            maxell=min(Lmax,N-i)
            best_ell=0; best_dist=0
            rng=(range(lo,hi) if tie_largest else range(hi-1,lo-1,-1))
            for ci in rng:
                s=cand[ci]; dist=i-s
                cap=maxell if overlap else min(maxell,dist)
                if cap<2: continue
                ell=2
                while ell<cap and tokens[i+ell]==tokens[s+ell]:
                    ell+=1
                if ell>best_ell:
                    best_ell=ell; best_dist=dist
                    if best_ell>=maxell and not tie_largest: break
            return (best_ell,best_dist)
        parse=[]; i=0
        while i<N:
            ell,dist=(0,0) if no_matches else best_match(i)
            take=ell>=min_match
            if take and lazy and i+1<N:
                nell,_nd=best_match(i+1)
                if nell>=min_match and nell>=ell+1:
                    take=False
            if take:
                parse.append((i,"match",(ell,dist),ell)); i+=ell
            else:
                parse.append((i,"literal",tokens[i],1)); i+=1
        seqs=[]; pending=[]
        for st,kind,val,span in parse:
            if kind=="literal":
                pending.append((st,val))
            else:
                seqs.append(dict(start=(pending[0][0] if pending
                                        else st),
                                 literals=list(pending),
                                 match=(val[0],val[1]),
                                 match_start=st))
                pending=[]
        if pending:
            seqs.append(dict(start=pending[0][0],
                             literals=list(pending),
                             match=None,match_start=None))
        lit_tokens=[a for s in seqs for _p,a in s["literals"]]
        alpha=sorted(fr)
        Wlit=max(1,clog2(V))
        if lit_mode=="huffman":
            lf=collections.Counter(lit_tokens)
            lit_lens=_pm_lengths_alpha(alpha,{a:lf.get(a,0)
                                              for a in alpha},15)
            lit_charge_of=lambda a: lit_lens[a]
        else:
            lit_lens={a:Wlit for a in alpha}
            lit_charge_of=lambda a: Wlit
        def ext_bytes(x):
            return 0 if x<15 else (x-15)//255+1
        header=32 if header_mode=="full" else 0
        endmark=32 if header_mode=="full" else 0
        seqs_out=[]; payload=0
        token_total=0; ext_total=0; offset_total=0; literal_total=0
        for idx,s in enumerate(seqs):
            LL=len(s["literals"])
            ML=s["match"][0] if s["match"] else 0
            OF=s["match"][1] if s["match"] else 0
            lit_c=sum(lit_charge_of(a) for _p,a in s["literals"])
            ll_ext=ext_bytes(LL)*8
            ml_ext=(ext_bytes(ML-4)*8 if s["match"] else 0)
            off_c=offset_width if s["match"] else 0
            charge=token_bits+ll_ext+ml_ext+off_c+lit_c
            s["lit_charge"]=lit_c; s["ll_ext"]=ll_ext
            s["ml_ext"]=ml_ext; s["off_charge"]=off_c
            s["seq_charge"]=token_bits+ll_ext+ml_ext+off_c
            s["charge"]=charge
            token_total+=token_bits; ext_total+=ll_ext+ml_ext
            offset_total+=off_c; literal_total+=lit_c
            payload+=charge
            if collect:
                seqs_out.append([idx+1,s["start"]+1,LL,ML,OF,
                                 [token_bits,ll_ext,ml_ext,off_c,
                                  lit_c,charge],payload])
        B=header+endmark+payload
        dec_ok=True; covered=0; consumed=B
        if collect:
            out=[]
            for s in seqs:
                for _p,a in s["literals"]:
                    out.append(a); covered+=1
                if s["match"] is not None:
                    ML,D=s["match"]
                    if D>len(out) or D<=0:
                        dec_ok=False; break
                    for _ in range(ML):
                        out.append(out[-D]); covered+=1
            dec_ok=bool(dec_ok and out==tokens and covered==N
                        and consumed==B)
        attr={}; tok_contains={}; match_cov={}
        lit_counts=collections.Counter(lit_tokens)
        if collect:
            for s in seqs:
                span=[a for _p,a in s["literals"]]
                for a in span:
                    attr[a]=attr.get(a,0.0)+lit_charge_of(a)
                if s["match"] is not None:
                    ML,D=s["match"]
                    cspan=tokens[s["match_start"]:s["match_start"]+ML]
                    span+=cspan
                    share=s["seq_charge"]/ML
                    for a in cspan:
                        match_cov[a]=match_cov.get(a,0)+1
                        attr[a]=attr.get(a,0.0)+share
                for a in set(span):
                    tok_contains[a]=tok_contains.get(a,0)+1
        n_match=sum(1 for s in seqs if s["match"] is not None)
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    endmark=endmark,payload=payload,Wlit=Wlit,
                    token_total=token_total,ext_total=ext_total,
                    offset_total=offset_total,
                    literal_total=literal_total,
                    seqs=seqs_out,raw_seqs=seqs,parse=parse,
                    dec_ok=dec_ok,covered=covered,consumed=consumed,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_seq=len(seqs),n_lit=len(lit_tokens),
                    n_match=n_match,alpha=alpha,lit_lens=lit_lens)
    def _snappy_encode(tokens,W=65536,Lmax=64,min_match=4,overlap=True,
                    lazy=False,tie_largest=False,copy_mode="cheapest",
                    lit_mode="fixed",preamble_mode="full",
                    lit_tag_mode="normal",no_matches=False,collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        pair_pos={}
        for j in range(N-1):
            pair_pos.setdefault((tokens[j],tokens[j+1]),[]).append(j)
        def best_match(i):
            if i<=0 or i>=N or i+1>=N: return (0,0)
            cand=pair_pos.get((tokens[i],tokens[i+1]),[])
            lo=_bisect4.bisect_left(cand,max(0,i-W))
            hi=_bisect4.bisect_left(cand,i)
            maxell=min(Lmax,N-i)
            best_ell=0; best_dist=0
            rng=(range(lo,hi) if tie_largest else range(hi-1,lo-1,-1))
            for ci in rng:
                s=cand[ci]; dist=i-s
                cap=maxell if overlap else min(maxell,dist)
                if cap<2: continue
                ell=2
                while ell<cap and tokens[i+ell]==tokens[s+ell]:
                    ell+=1
                if ell>best_ell:
                    best_ell=ell; best_dist=dist
                    if best_ell>=maxell and not tie_largest: break
            return (best_ell,best_dist)
        parse=[]; i=0
        while i<N:
            ell,dist=(0,0) if no_matches else best_match(i)
            take=ell>=min_match
            if take and lazy and i+1<N:
                nell,_nd=best_match(i+1)
                if nell>=min_match and nell>=ell+1:
                    take=False
            if take:
                parse.append((i,"match",(ell,dist),ell)); i+=ell
            else:
                parse.append((i,"literal",tokens[i],1)); i+=1
        elems=[]; pending=[]
        for st,kind,val,span in parse:
            if kind=="literal":
                pending.append((st,val))
            else:
                if pending:
                    elems.append(dict(kind="literal",start=pending[0][0],
                                      literals=list(pending),match=None))
                    pending=[]
                elems.append(dict(kind="match",start=st,literals=[],
                                  match=(val[0],val[1])))
        if pending:
            elems.append(dict(kind="literal",start=pending[0][0],
                              literals=list(pending),match=None))
        lit_tokens=[a for e in elems for _p,a in e["literals"]]
        alpha=sorted(fr)
        Wlit=max(1,clog2(V))
        if lit_mode=="huffman":
            lf=collections.Counter(lit_tokens)
            lit_lens=_pm_lengths_alpha(alpha,{a:lf.get(a,0)
                                              for a in alpha},15)
            lit_charge_of=lambda a: lit_lens[a]
        else:
            lit_lens={a:Wlit for a in alpha}
            lit_charge_of=lambda a: Wlit
        def lit_tag_bytes(LL):
            if lit_tag_mode=="extended2": return 2
            if LL-1<60: return 1
            return min(5,1+max(1,((LL-1).bit_length()+7)//8))
        def copy_class(ML,OF):
            if copy_mode=="copy2": return 2
            if copy_mode=="copy4": return 4
            if ML<=11 and OF<2048: return 1
            if OF<65536: return 2
            return 4
        preamble=(max(1,(N.bit_length()+6)//7)*8
                  if preamble_mode=="full" else 0)
        elems_out=[]; payload=0
        lit_tag_total=0; lit_payload_total=0
        copy_totals={1:0,2:0,4:0}; copy_counts={1:0,2:0,4:0}
        short_lit=0; ext_lit=0
        for idx,e in enumerate(elems):
            if e["kind"]=="literal":
                LL=len(e["literals"])
                tag=lit_tag_bytes(LL)*8
                lit_c=sum(lit_charge_of(a) for _p,a in e["literals"])
                charge=tag+lit_c
                e["tag"]=tag; e["lit_charge"]=lit_c; e["charge"]=charge
                e["copy_class"]=0
                lit_tag_total+=tag; lit_payload_total+=lit_c
                if LL<=60: short_lit+=1
                else: ext_lit+=1
                row=[idx+1,"literal",e["start"]+1,LL,0,charge,0]
            else:
                ML,OF=e["match"]
                cc=copy_class(ML,OF)
                charge={1:16,2:24,4:40}[cc]
                e["tag"]=0; e["lit_charge"]=0; e["charge"]=charge
                e["copy_class"]=cc
                copy_totals[cc]+=charge; copy_counts[cc]+=1
                row=[idx+1,"match",e["start"]+1,ML,OF,charge,0]
            payload+=charge
            if collect:
                row[6]=payload; elems_out.append(row)
        B=preamble+payload
        dec_ok=True; covered=0; consumed=B
        if collect:
            out=[]
            for e in elems:
                if e["kind"]=="literal":
                    for _p,a in e["literals"]:
                        out.append(a); covered+=1
                else:
                    ML,D=e["match"]
                    if D>len(out) or D<=0:
                        dec_ok=False; break
                    for _ in range(ML):
                        out.append(out[-D]); covered+=1
            dec_ok=bool(dec_ok and out==tokens and covered==N
                        and consumed==B)
        attr={}; tok_contains={}; match_cov={}
        lit_counts=collections.Counter(lit_tokens)
        if collect:
            for e in elems:
                if e["kind"]=="literal":
                    span=[a for _p,a in e["literals"]]
                    share=e["tag"]/len(span) if span else 0.0
                    for a in span:
                        attr[a]=attr.get(a,0.0)+lit_charge_of(a)+share
                else:
                    ML,D=e["match"]
                    span=tokens[e["start"]:e["start"]+ML]
                    share=e["charge"]/ML
                    for a in span:
                        match_cov[a]=match_cov.get(a,0)+1
                        attr[a]=attr.get(a,0.0)+share
                for a in set(span):
                    tok_contains[a]=tok_contains.get(a,0)+1
        n_match=sum(1 for e in elems if e["kind"]=="match")
        n_lit_elem=len(elems)-n_match
        return dict(N=N,V=V,B=B,bpt=div(B,N),preamble=preamble,
                    payload=payload,Wlit=Wlit,
                    lit_tag_total=lit_tag_total,
                    lit_payload_total=lit_payload_total,
                    copy_totals=copy_totals,copy_counts=copy_counts,
                    short_lit=short_lit,ext_lit=ext_lit,
                    elems=elems_out,raw_elems=elems,parse=parse,
                    dec_ok=dec_ok,covered=covered,consumed=consumed,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=len(elems),n_lit_elem=n_lit_elem,
                    n_lit=len(lit_tokens),n_match=n_match,
                    alpha=alpha,lit_lens=lit_lens)
    def _lzo_encode(tokens,W=65536,Lmax=64,min_match=3,overlap=True,
                    lazy=False,tie_largest=False,copy_mode="cheapest",
                    lit_mode="fixed",header_mode="full",
                    lit_tag_mode="normal",no_matches=False,collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        pair_pos={}
        for j in range(N-1):
            pair_pos.setdefault((tokens[j],tokens[j+1]),[]).append(j)
        def best_match(i):
            if i<=0 or i>=N or i+1>=N: return (0,0)
            cand=pair_pos.get((tokens[i],tokens[i+1]),[])
            lo=_bisect4.bisect_left(cand,max(0,i-W))
            hi=_bisect4.bisect_left(cand,i)
            maxell=min(Lmax,N-i)
            best_ell=0; best_dist=0
            rng=(range(lo,hi) if tie_largest else range(hi-1,lo-1,-1))
            for ci in rng:
                s=cand[ci]; dist=i-s
                cap=maxell if overlap else min(maxell,dist)
                if cap<2: continue
                ell=2
                while ell<cap and tokens[i+ell]==tokens[s+ell]:
                    ell+=1
                if ell>best_ell:
                    best_ell=ell; best_dist=dist
                    if best_ell>=maxell and not tie_largest: break
            return (best_ell,best_dist)
        parse=[]; i=0
        while i<N:
            ell,dist=(0,0) if no_matches else best_match(i)
            take=ell>=min_match
            if take and lazy and i+1<N:
                nell,_nd=best_match(i+1)
                if nell>=min_match and nell>=ell+1:
                    take=False
            if take:
                parse.append((i,"match",(ell,dist),ell)); i+=ell
            else:
                parse.append((i,"literal",tokens[i],1)); i+=1
        elems=[]; pending=[]
        for st,kind,val,span in parse:
            if kind=="literal":
                pending.append((st,val))
            else:
                if pending:
                    elems.append(dict(kind="literal",start=pending[0][0],
                                      literals=list(pending),match=None))
                    pending=[]
                elems.append(dict(kind="match",start=st,literals=[],
                                  match=(val[0],val[1])))
        if pending:
            elems.append(dict(kind="literal",start=pending[0][0],
                              literals=list(pending),match=None))
        lit_tokens=[a for e in elems for _p,a in e["literals"]]
        alpha=sorted(fr)
        Wlit=max(1,clog2(V))
        if lit_mode=="huffman":
            lf=collections.Counter(lit_tokens)
            lit_lens=_pm_lengths_alpha(alpha,{a:lf.get(a,0)
                                              for a in alpha},15)
            lit_charge_of=lambda a: lit_lens[a]
        else:
            lit_lens={a:Wlit for a in alpha}
            lit_charge_of=lambda a: Wlit
        def lit_tag_bytes(LL):
            if lit_tag_mode=="extended2": return 2
            if LL<=18: return 1
            return 1+((LL-18+254)//255)
        def copy_class(ML,OF):
            if copy_mode=="medium": return 2
            if copy_mode=="long": return 3
            if ML<=8 and OF<=16384: return 1
            if ML<=33 and OF<=49151: return 2
            return 3
        header=24 if header_mode=="full" else 0
        eos=24 if header_mode=="full" else 0
        elems_out=[]; payload=0
        lit_tag_total=0; lit_payload_total=0
        copy_totals={1:0,2:0,3:0}; copy_counts={1:0,2:0,3:0}
        short_lit=0; ext_lit=0
        for idx,e in enumerate(elems):
            if e["kind"]=="literal":
                LL=len(e["literals"])
                tag=lit_tag_bytes(LL)*8
                lit_c=sum(lit_charge_of(a) for _p,a in e["literals"])
                charge=tag+lit_c
                e["tag"]=tag; e["lit_charge"]=lit_c; e["charge"]=charge
                e["copy_class"]=0
                lit_tag_total+=tag; lit_payload_total+=lit_c
                if LL<=18: short_lit+=1
                else: ext_lit+=1
                row=[idx+1,"literal",e["start"]+1,LL,0,charge,0]
            else:
                ML,OF=e["match"]
                cc=copy_class(ML,OF)
                charge=({1:16,2:24}[cc] if cc<3 else 24+8*((ML-33+254)//255 if ML>33 else 0))
                e["tag"]=0; e["lit_charge"]=0; e["charge"]=charge
                e["copy_class"]=cc
                copy_totals[cc]+=charge; copy_counts[cc]+=1
                row=[idx+1,"match",e["start"]+1,ML,OF,charge,0]
            payload+=charge
            if collect:
                row[6]=payload; elems_out.append(row)
        B=header+payload+eos
        dec_ok=True; covered=0; consumed=B
        if collect:
            out=[]
            for e in elems:
                if e["kind"]=="literal":
                    for _p,a in e["literals"]:
                        out.append(a); covered+=1
                else:
                    ML,D=e["match"]
                    if D>len(out) or D<=0:
                        dec_ok=False; break
                    for _ in range(ML):
                        out.append(out[-D]); covered+=1
            dec_ok=bool(dec_ok and out==tokens and covered==N
                        and consumed==B)
        attr={}; tok_contains={}; match_cov={}
        lit_counts=collections.Counter(lit_tokens)
        if collect:
            for e in elems:
                if e["kind"]=="literal":
                    span=[a for _p,a in e["literals"]]
                    share=e["tag"]/len(span) if span else 0.0
                    for a in span:
                        attr[a]=attr.get(a,0.0)+lit_charge_of(a)+share
                else:
                    ML,D=e["match"]
                    span=tokens[e["start"]:e["start"]+ML]
                    share=e["charge"]/ML
                    for a in span:
                        match_cov[a]=match_cov.get(a,0)+1
                        attr[a]=attr.get(a,0.0)+share
                for a in set(span):
                    tok_contains[a]=tok_contains.get(a,0)+1
        n_match=sum(1 for e in elems if e["kind"]=="match")
        n_lit_elem=len(elems)-n_match
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,eos=eos,
                    payload=payload,Wlit=Wlit,
                    lit_tag_total=lit_tag_total,
                    lit_payload_total=lit_payload_total,
                    copy_totals=copy_totals,copy_counts=copy_counts,
                    short_lit=short_lit,ext_lit=ext_lit,
                    elems=elems_out,raw_elems=elems,parse=parse,
                    dec_ok=dec_ok,covered=covered,consumed=consumed,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=len(elems),n_lit_elem=n_lit_elem,
                    n_lit=len(lit_tokens),n_match=n_match,
                    alpha=alpha,lit_lens=lit_lens)
    def _lzma_encode(tokens,W=4096,Lmax=273,min_match=2,overlap=True,
                     lazy=False,tie_largest=False,rep_ring=4,
                     lit_mode="fixed",header_mode="full",
                     no_matches=False,collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        pair_pos={}
        for j in range(N-1):
            pair_pos.setdefault((tokens[j],tokens[j+1]),[]).append(j)
        def best_match(i):
            if i<=0 or i>=N or i+1>=N: return (0,0)
            cand=pair_pos.get((tokens[i],tokens[i+1]),[])
            lo=_bisect4.bisect_left(cand,max(0,i-W))
            hi=_bisect4.bisect_left(cand,i)
            maxell=min(Lmax,N-i)
            best_ell=0; best_dist=0
            rng=(range(lo,hi) if tie_largest else range(hi-1,lo-1,-1))
            for ci in rng:
                s=cand[ci]; dist=i-s
                cap=maxell if overlap else min(maxell,dist)
                if cap<2: continue
                ell=2
                while ell<cap and tokens[i+ell]==tokens[s+ell]:
                    ell+=1
                if ell>best_ell:
                    best_ell=ell; best_dist=dist
                    if best_ell>=maxell and not tie_largest: break
            return (best_ell,best_dist)
        parse=[]; i=0
        while i<N:
            ell,dist=(0,0) if no_matches else best_match(i)
            take=ell>=min_match
            if take and lazy and i+1<N:
                nell,_nd=best_match(i+1)
                if nell>=min_match and nell>=ell+1:
                    take=False
            if take:
                parse.append((i,"match",(ell,dist),ell)); i+=ell
            else:
                parse.append((i,"literal",tokens[i],1)); i+=1
        lit_tokens=[val for _st,kind,val,_sp in parse if kind=="literal"]
        alpha=sorted(fr)
        Wlit=max(1,clog2(V))
        if lit_mode=="huffman":
            lf=collections.Counter(lit_tokens)
            lit_lens=_pm_lengths_alpha(alpha,{a:lf.get(a,0)
                                              for a in alpha},15)
            lit_charge_of=lambda a: 2+lit_lens[a]
        else:
            lit_lens={a:Wlit for a in alpha}
            lit_charge_of=lambda a: 2+Wlit
        header=104 if header_mode=="full" else 0
        eos=32 if header_mode=="full" else 0
        rep_bits=max(1,clog2(rep_ring)) if rep_ring>0 else 0
        ring=[]; elems=[]; elems_out=[]; payload=0
        lit_total=0; rep_total=0; explicit_total=0
        n_rep=0; n_explicit=0; rep_index_counts=collections.Counter()
        for idx,(st,kind,val,span) in enumerate(parse):
            if kind=="literal":
                charge=lit_charge_of(val); lit_total+=charge
                e=dict(kind="literal",start=st,literals=[(st,val)],
                       match=None,rep_index=-1,charge=charge)
                row=[idx+1,"literal",st+1,1,0,-1,charge,0]
            else:
                ML,OF=val
                if rep_ring>0 and OF in ring:
                    ri=ring.index(OF)
                    charge=2+rep_bits+clog2(ML)
                    rep_total+=charge; n_rep+=1
                    rep_index_counts[ri]+=1
                else:
                    ri=-1
                    charge=2+6+12+clog2(ML)
                    explicit_total+=charge; n_explicit+=1
                if rep_ring>0:
                    if OF in ring: ring.remove(OF)
                    ring.insert(0,OF); ring=ring[:rep_ring]
                e=dict(kind="match",start=st,literals=[],
                       match=(ML,OF),rep_index=ri,charge=charge)
                row=[idx+1,"match",st+1,ML,OF,ri,charge,0]
            payload+=charge; elems.append(e)
            if collect:
                row[7]=payload; elems_out.append(row)
        B=header+payload+eos
        dec_ok=True; covered=0; consumed=B
        if collect:
            out=[]
            for e in elems:
                if e["kind"]=="literal":
                    for _p,a in e["literals"]:
                        out.append(a); covered+=1
                else:
                    ML,D=e["match"]
                    if D>len(out) or D<=0:
                        dec_ok=False; break
                    for _ in range(ML):
                        out.append(out[-D]); covered+=1
            dec_ok=bool(dec_ok and out==tokens and covered==N
                        and consumed==B)
        attr={}; tok_contains={}; match_cov={}
        lit_counts=collections.Counter(lit_tokens)
        if collect:
            for e in elems:
                if e["kind"]=="literal":
                    span=[a for _p,a in e["literals"]]
                    for a in span:
                        attr[a]=attr.get(a,0.0)+e["charge"]
                else:
                    ML,D=e["match"]
                    span=tokens[e["start"]:e["start"]+ML]
                    share=e["charge"]/ML
                    for a in span:
                        match_cov[a]=match_cov.get(a,0)+1
                        attr[a]=attr.get(a,0.0)+share
                for a in set(span):
                    tok_contains[a]=tok_contains.get(a,0)+1
        n_match=sum(1 for e in elems if e["kind"]=="match")
        n_lit_elem=len(elems)-n_match
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,eos=eos,
                    payload=payload,Wlit=Wlit,
                    lit_total=lit_total,rep_total=rep_total,
                    explicit_total=explicit_total,
                    n_rep=n_rep,n_explicit=n_explicit,
                    rep_index_counts=rep_index_counts,
                    elems=elems_out,raw_elems=elems,parse=parse,
                    dec_ok=dec_ok,covered=covered,consumed=consumed,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=len(elems),n_lit_elem=n_lit_elem,
                    n_lit=len(lit_tokens),n_match=n_match,
                    alpha=alpha,lit_lens=lit_lens)
    def _lzf_encode(tokens,W=8192,Lmax=262,min_match=3,overlap=True,
                    lazy=False,tie_largest=False,lit_cap=32,
                    lit_mode="fixed",header_bits=0,short_max=8,
                    no_matches=False,collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        pair_pos={}
        for j in range(N-1):
            pair_pos.setdefault((tokens[j],tokens[j+1]),[]).append(j)
        def best_match(i):
            if i<=0 or i>=N or i+1>=N: return (0,0)
            cand=pair_pos.get((tokens[i],tokens[i+1]),[])
            lo=_bisect4.bisect_left(cand,max(0,i-W))
            hi=_bisect4.bisect_left(cand,i)
            maxell=min(Lmax,N-i)
            best_ell=0; best_dist=0
            rng=(range(lo,hi) if tie_largest else range(hi-1,lo-1,-1))
            for ci in rng:
                s=cand[ci]; dist=i-s
                cap=maxell if overlap else min(maxell,dist)
                if cap<2: continue
                ell=2
                while ell<cap and tokens[i+ell]==tokens[s+ell]:
                    ell+=1
                if ell>best_ell:
                    best_ell=ell; best_dist=dist
                    if best_ell>=maxell and not tie_largest: break
            return (best_ell,best_dist)
        parse=[]; i=0
        while i<N:
            ell,dist=(0,0) if no_matches else best_match(i)
            take=ell>=min_match
            if take and lazy and i+1<N:
                nell,_nd=best_match(i+1)
                if nell>=min_match and nell>=ell+1:
                    take=False
            if take:
                parse.append((i,"match",(ell,dist),ell)); i+=ell
            else:
                parse.append((i,"literal",tokens[i],1)); i+=1
        elems=[]; pending=[]
        def flush():
            while pending:
                chunk=pending[:lit_cap]; del pending[:lit_cap]
                elems.append(dict(kind="literal",start=chunk[0][0],
                                  literals=list(chunk),match=None))
        for st,kind,val,span in parse:
            if kind=="literal":
                pending.append((st,val))
            else:
                flush()
                elems.append(dict(kind="match",start=st,literals=[],
                                  match=(val[0],val[1])))
        flush()
        lit_tokens=[a for e in elems for _p,a in e["literals"]]
        alpha=sorted(fr)
        Wlit=max(1,clog2(V))
        if lit_mode=="huffman":
            lf=collections.Counter(lit_tokens)
            lit_lens=_pm_lengths_alpha(alpha,{a:lf.get(a,0)
                                              for a in alpha},15)
            lit_charge_of=lambda a: lit_lens[a]
        else:
            lit_lens={a:Wlit for a in alpha}
            lit_charge_of=lambda a: Wlit
        header=header_bits
        elems_out=[]; payload=0
        control_total=0; lit_payload_total=0
        short_total=0; long_total=0; n_short=0; n_long=0
        for idx,e in enumerate(elems):
            if e["kind"]=="literal":
                LL=len(e["literals"])
                lit_c=sum(lit_charge_of(a) for _p,a in e["literals"])
                charge=8+lit_c
                e["tag"]=8; e["lit_charge"]=lit_c; e["charge"]=charge
                control_total+=8; lit_payload_total+=lit_c
                row=[idx+1,"literal",e["start"]+1,LL,0,charge,0]
            else:
                ML,OF=e["match"]
                if ML<=short_max:
                    charge=16; short_total+=charge; n_short+=1
                else:
                    charge=24; long_total+=charge; n_long+=1
                e["tag"]=0; e["lit_charge"]=0; e["charge"]=charge
                row=[idx+1,"match",e["start"]+1,ML,OF,charge,0]
            payload+=charge
            if collect:
                row[6]=payload; elems_out.append(row)
        B=header+payload
        dec_ok=True; covered=0; consumed=B
        if collect:
            out=[]
            for e in elems:
                if e["kind"]=="literal":
                    for _p,a in e["literals"]:
                        out.append(a); covered+=1
                else:
                    ML,D=e["match"]
                    if D>len(out) or D<=0:
                        dec_ok=False; break
                    for _ in range(ML):
                        out.append(out[-D]); covered+=1
            dec_ok=bool(dec_ok and out==tokens and covered==N
                        and consumed==B)
        attr={}; tok_contains={}; match_cov={}
        lit_counts=collections.Counter(lit_tokens)
        if collect:
            for e in elems:
                if e["kind"]=="literal":
                    span=[a for _p,a in e["literals"]]
                    share=e["charge"]/len(span) if span else 0.0
                    for a in span:
                        attr[a]=attr.get(a,0.0)+share
                else:
                    ML,D=e["match"]
                    span=tokens[e["start"]:e["start"]+ML]
                    share=e["charge"]/ML
                    for a in span:
                        match_cov[a]=match_cov.get(a,0)+1
                        attr[a]=attr.get(a,0.0)+share
                for a in set(span):
                    tok_contains[a]=tok_contains.get(a,0)+1
        n_match=sum(1 for e in elems if e["kind"]=="match")
        n_lit_elem=len(elems)-n_match
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=lit_payload_total,
                    short_total=short_total,long_total=long_total,
                    n_short=n_short,n_long=n_long,
                    elems=elems_out,raw_elems=elems,parse=parse,
                    dec_ok=dec_ok,covered=covered,consumed=consumed,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=len(elems),n_lit_elem=n_lit_elem,
                    n_lit=len(lit_tokens),n_match=n_match,
                    alpha=alpha,lit_lens=lit_lens)
    def _lzjb_encode(tokens,W=1024,Lmax=10,min_match=3,overlap=True,
                    lazy=False,tie_largest=False,block_size=8,
                    lit_mode="fixed",header_bits=0,match_bits=16,
                    no_matches=False,collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        pair_pos={}
        for j in range(N-1):
            pair_pos.setdefault((tokens[j],tokens[j+1]),[]).append(j)
        def best_match(i):
            if i<=0 or i>=N or i+1>=N: return (0,0)
            cand=pair_pos.get((tokens[i],tokens[i+1]),[])
            lo=_bisect4.bisect_left(cand,max(0,i-W))
            hi=_bisect4.bisect_left(cand,i)
            maxell=min(Lmax,N-i)
            best_ell=0; best_dist=0
            rng=(range(lo,hi) if tie_largest else range(hi-1,lo-1,-1))
            for ci in rng:
                s=cand[ci]; dist=i-s
                cap=maxell if overlap else min(maxell,dist)
                if cap<2: continue
                ell=2
                while ell<cap and tokens[i+ell]==tokens[s+ell]:
                    ell+=1
                if ell>best_ell:
                    best_ell=ell; best_dist=dist
                    if best_ell>=maxell and not tie_largest: break
            return (best_ell,best_dist)
        parse=[]; i=0
        while i<N:
            ell,dist=(0,0) if no_matches else best_match(i)
            take=ell>=min_match
            if take and lazy and i+1<N:
                nell,_nd=best_match(i+1)
                if nell>=min_match and nell>=ell+1:
                    take=False
            if take:
                parse.append((i,"match",(ell,dist),ell)); i+=ell
            else:
                parse.append((i,"literal",tokens[i],1)); i+=1
        elems=[]
        for st,kind,val,span in parse:
            if kind=="literal":
                elems.append(dict(kind="literal",start=st,
                                  literals=[(st,val)],match=None))
            else:
                elems.append(dict(kind="match",start=st,literals=[],
                                  match=(val[0],val[1])))
        lit_tokens=[a for e in elems for _p,a in e["literals"]]
        alpha=sorted(fr)
        Wlit=max(1,clog2(V))
        if lit_mode=="huffman":
            lf=collections.Counter(lit_tokens)
            lit_lens=_pm_lengths_alpha(alpha,{a:lf.get(a,0)
                                              for a in alpha},15)
            lit_charge_of=lambda a: lit_lens[a]
        else:
            lit_lens={a:Wlit for a in alpha}
            lit_charge_of=lambda a: Wlit
        header=header_bits
        n_items=len(elems)
        n_blocks=(n_items+block_size-1)//block_size if n_items else 0
        mask_total=8*n_blocks
        elems_out=[]; payload=mask_total
        lit_total=0; match_total=0; n_match=0
        cum=0.0
        for idx,e in enumerate(elems):
            blk_start=(idx//block_size)*block_size
            blk_size=min(block_size,n_items-blk_start)
            mask_share=8.0/blk_size
            if e["kind"]=="literal":
                lit_c=lit_charge_of(e["literals"][0][1])
                charge=lit_c; lit_total+=lit_c
                e["tag"]=mask_share; e["lit_charge"]=lit_c
                row=[idx+1,"literal",e["start"]+1,1,0,
                     r(charge+mask_share),0]
            else:
                ML,OF=e["match"]; charge=match_bits
                match_total+=charge; n_match+=1
                e["tag"]=mask_share; e["lit_charge"]=0
                row=[idx+1,"match",e["start"]+1,ML,OF,
                     r(charge+mask_share),0]
            e["charge"]=charge; e["mask_share"]=mask_share
            payload+=charge; cum+=charge+mask_share
            if collect:
                row[6]=r(cum); elems_out.append(row)
        B=header+payload
        dec_ok=True; covered=0; consumed=B
        if collect:
            out=[]
            for e in elems:
                if e["kind"]=="literal":
                    for _p,a in e["literals"]:
                        out.append(a); covered+=1
                else:
                    ML,D=e["match"]
                    if D>len(out) or D<=0:
                        dec_ok=False; break
                    for _ in range(ML):
                        out.append(out[-D]); covered+=1
            dec_ok=bool(dec_ok and out==tokens and covered==N
                        and consumed==B)
        attr={}; tok_contains={}; match_cov={}
        lit_counts=collections.Counter(lit_tokens)
        if collect:
            for e in elems:
                if e["kind"]=="literal":
                    span=[a for _p,a in e["literals"]]
                    share=(e["charge"]+e["mask_share"])/len(span)
                    for a in span:
                        attr[a]=attr.get(a,0.0)+share
                else:
                    ML,D=e["match"]
                    span=tokens[e["start"]:e["start"]+ML]
                    share=(e["charge"]+e["mask_share"])/ML
                    for a in span:
                        match_cov[a]=match_cov.get(a,0)+1
                        attr[a]=attr.get(a,0.0)+share
                for a in set(span):
                    tok_contains[a]=tok_contains.get(a,0)+1
        n_lit_elem=n_items-n_match
        full_blocks=n_items//block_size if block_size else 0
        partial_blocks=n_blocks-full_blocks
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=mask_total,
                    lit_payload_total=lit_total,
                    short_total=match_total,long_total=3*n_match,
                    n_short=full_blocks,n_long=partial_blocks,
                    n_blocks=n_blocks,block_size=block_size,
                    elems=elems_out,raw_elems=elems,parse=parse,
                    dec_ok=dec_ok,covered=covered,consumed=consumed,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=n_items,n_lit_elem=n_lit_elem,
                    n_lit=len(lit_tokens),n_match=n_match,
                    alpha=alpha,lit_lens=lit_lens)
    def _lzrw_encode(tokens,W=4096,Lmax=18,min_match=3,overlap=True,
                    lazy=False,tie_largest=False,block_size=8,
                    lit_mode="fixed",header_bits=0,match_bits=16,
                    no_matches=False,collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        pair_pos={}
        for j in range(N-1):
            pair_pos.setdefault((tokens[j],tokens[j+1]),[]).append(j)
        def best_match(i):
            if i<=0 or i>=N or i+1>=N: return (0,0)
            cand=pair_pos.get((tokens[i],tokens[i+1]),[])
            lo=_bisect4.bisect_left(cand,max(0,i-W))
            hi=_bisect4.bisect_left(cand,i)
            maxell=min(Lmax,N-i)
            best_ell=0; best_dist=0
            rng=(range(lo,hi) if tie_largest else range(hi-1,lo-1,-1))
            for ci in rng:
                s=cand[ci]; dist=i-s
                cap=maxell if overlap else min(maxell,dist)
                if cap<2: continue
                ell=2
                while ell<cap and tokens[i+ell]==tokens[s+ell]:
                    ell+=1
                if ell>best_ell:
                    best_ell=ell; best_dist=dist
                    if best_ell>=maxell and not tie_largest: break
            return (best_ell,best_dist)
        parse=[]; i=0
        while i<N:
            ell,dist=(0,0) if no_matches else best_match(i)
            take=ell>=min_match
            if take and lazy and i+1<N:
                nell,_nd=best_match(i+1)
                if nell>=min_match and nell>=ell+1:
                    take=False
            if take:
                parse.append((i,"match",(ell,dist),ell)); i+=ell
            else:
                parse.append((i,"literal",tokens[i],1)); i+=1
        elems=[]
        for st,kind,val,span in parse:
            if kind=="literal":
                elems.append(dict(kind="literal",start=st,
                                  literals=[(st,val)],match=None))
            else:
                elems.append(dict(kind="match",start=st,literals=[],
                                  match=(val[0],val[1])))
        lit_tokens=[a for e in elems for _p,a in e["literals"]]
        alpha=sorted(fr)
        Wlit=max(1,clog2(V))
        if lit_mode=="huffman":
            lf=collections.Counter(lit_tokens)
            lit_lens=_pm_lengths_alpha(alpha,{a:lf.get(a,0)
                                              for a in alpha},15)
            lit_charge_of=lambda a: lit_lens[a]
        else:
            lit_lens={a:Wlit for a in alpha}
            lit_charge_of=lambda a: Wlit
        header=header_bits
        n_items=len(elems)
        n_blocks=(n_items+block_size-1)//block_size if n_items else 0
        mask_total=8*n_blocks
        elems_out=[]; payload=mask_total
        lit_total=0; match_total=0; n_match=0
        cum=0.0
        for idx,e in enumerate(elems):
            blk_start=(idx//block_size)*block_size
            blk_size=min(block_size,n_items-blk_start)
            mask_share=8.0/blk_size
            if e["kind"]=="literal":
                lit_c=lit_charge_of(e["literals"][0][1])
                charge=lit_c; lit_total+=lit_c
                e["tag"]=mask_share; e["lit_charge"]=lit_c
                row=[idx+1,"literal",e["start"]+1,1,0,
                     r(charge+mask_share),0]
            else:
                ML,OF=e["match"]; charge=match_bits
                match_total+=charge; n_match+=1
                e["tag"]=mask_share; e["lit_charge"]=0
                row=[idx+1,"match",e["start"]+1,ML,OF,
                     r(charge+mask_share),0]
            e["charge"]=charge; e["mask_share"]=mask_share
            payload+=charge; cum+=charge+mask_share
            if collect:
                row[6]=r(cum); elems_out.append(row)
        B=header+payload
        dec_ok=True; covered=0; consumed=B
        if collect:
            out=[]
            for e in elems:
                if e["kind"]=="literal":
                    for _p,a in e["literals"]:
                        out.append(a); covered+=1
                else:
                    ML,D=e["match"]
                    if D>len(out) or D<=0:
                        dec_ok=False; break
                    for _ in range(ML):
                        out.append(out[-D]); covered+=1
            dec_ok=bool(dec_ok and out==tokens and covered==N
                        and consumed==B)
        attr={}; tok_contains={}; match_cov={}
        lit_counts=collections.Counter(lit_tokens)
        if collect:
            for e in elems:
                if e["kind"]=="literal":
                    span=[a for _p,a in e["literals"]]
                    share=(e["charge"]+e["mask_share"])/len(span)
                    for a in span:
                        attr[a]=attr.get(a,0.0)+share
                else:
                    ML,D=e["match"]
                    span=tokens[e["start"]:e["start"]+ML]
                    share=(e["charge"]+e["mask_share"])/ML
                    for a in span:
                        match_cov[a]=match_cov.get(a,0)+1
                        attr[a]=attr.get(a,0.0)+share
                for a in set(span):
                    tok_contains[a]=tok_contains.get(a,0)+1
        n_lit_elem=n_items-n_match
        full_blocks=n_items//block_size if block_size else 0
        partial_blocks=n_blocks-full_blocks
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=mask_total,
                    lit_payload_total=lit_total,
                    short_total=match_total,long_total=0,
                    n_short=full_blocks,n_long=partial_blocks,
                    n_blocks=n_blocks,block_size=block_size,
                    elems=elems_out,raw_elems=elems,parse=parse,
                    dec_ok=dec_ok,covered=covered,consumed=consumed,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=n_items,n_lit_elem=n_lit_elem,
                    n_lit=len(lit_tokens),n_match=n_match,
                    alpha=alpha,lit_lens=lit_lens)
    def _lznt1_encode(tokens,W=4096,chunk_size=4096,min_match=3,
                    overlap=True,lazy=False,tie_largest=False,
                    block_size=8,lit_mode="fixed",header_bits=16,
                    match_bits=16,fixed_lb=None,no_matches=False,
                    collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        pair_pos={}
        for j in range(N-1):
            pair_pos.setdefault((tokens[j],tokens[j+1]),[]).append(j)
        def lb_of(pos):
            if fixed_lb is not None: return fixed_lb
            for lim,lb in ((16,12),(32,11),(64,10),(128,9),(256,8),
                           (512,7),(1024,6),(2048,5)):
                if pos<lim: return lb
            return 4
        def best_match(i,cs,ce):
            pos=i-cs
            if pos<=0 or i+1>=ce: return (0,0,lb_of(pos))
            lb=lb_of(pos)
            maxell=min((1<<lb)+2,ce-i)
            maxof=min(W,pos,1<<(16-lb))
            cand=pair_pos.get((tokens[i],tokens[i+1]),[])
            lo=_bisect4.bisect_left(cand,i-maxof)
            hi=_bisect4.bisect_left(cand,i)
            best_ell=0; best_dist=0
            rng=(range(lo,hi) if tie_largest else range(hi-1,lo-1,-1))
            for ci in rng:
                s=cand[ci]; dist=i-s
                if s<cs: continue
                cap=maxell if overlap else min(maxell,dist)
                if cap<2: continue
                ell=2
                while ell<cap and tokens[i+ell]==tokens[s+ell]:
                    ell+=1
                if ell>best_ell:
                    best_ell=ell; best_dist=dist
                    if best_ell>=maxell and not tie_largest: break
            return (best_ell,best_dist,lb)
        parse=[]
        n_chunks=(N+chunk_size-1)//chunk_size if N else 0
        for ch in range(n_chunks):
            cs=ch*chunk_size; ce=min(N,cs+chunk_size); i=cs
            while i<ce:
                ell,dist,lb=((0,0,lb_of(i-cs)) if no_matches
                             else best_match(i,cs,ce))
                take=ell>=min_match
                if take and lazy and i+1<ce:
                    nell,_nd,_nlb=best_match(i+1,cs,ce)
                    if nell>=min_match and nell>=ell+1:
                        take=False
                if take:
                    parse.append((i,ch,"match",(ell,dist),ell,lb)); i+=ell
                else:
                    parse.append((i,ch,"literal",tokens[i],1,0)); i+=1
        elems=[]
        for st,ch,kind,val,span,lb in parse:
            if kind=="literal":
                elems.append(dict(kind="literal",start=st,chunk=ch,
                                  pos=st-ch*chunk_size,lb=0,
                                  literals=[(st,val)],match=None))
            else:
                elems.append(dict(kind="match",start=st,chunk=ch,
                                  pos=st-ch*chunk_size,lb=lb,
                                  literals=[],match=(val[0],val[1])))
        lit_tokens=[a for e in elems for _p,a in e["literals"]]
        alpha=sorted(fr)
        Wlit=max(1,clog2(V))
        if lit_mode=="huffman":
            lf=collections.Counter(lit_tokens)
            lit_lens=_pm_lengths_alpha(alpha,{a:lf.get(a,0)
                                              for a in alpha},15)
            lit_charge_of=lambda a: lit_lens[a]
        else:
            lit_lens={a:Wlit for a in alpha}
            lit_charge_of=lambda a: Wlit
        header=header_bits*n_chunks
        n_items=len(elems)
        # per-chunk item counts, block grouping resets per chunk
        chunk_items=collections.Counter(e["chunk"] for e in elems)
        block_sizes=[]; block_starts=[]
        for ch in range(n_chunks):
            cnt=chunk_items.get(ch,0)
            first_idx=sum(chunk_items.get(c,0) for c in range(ch))
            done=0
            while done<cnt:
                bs=min(block_size,cnt-done)
                block_sizes.append(bs)
                block_starts.append(elems[first_idx+done]["start"])
                done+=bs
        n_blocks=len(block_sizes)
        mask_total=8*n_blocks
        elems_out=[]; payload=mask_total
        lit_total=0; match_total=0; n_match=0
        cum=0.0; idx_in_chunk=collections.Counter()
        for idx,e in enumerate(elems):
            ch=e["chunk"]; iic=idx_in_chunk[ch]; idx_in_chunk[ch]+=1
            blk_start=(iic//block_size)*block_size
            blk_size=min(block_size,chunk_items[ch]-blk_start)
            mask_share=8.0/blk_size
            header_share=(header_bits/chunk_items[ch]
                          if chunk_items[ch] else 0.0)
            if e["kind"]=="literal":
                lit_c=lit_charge_of(e["literals"][0][1])
                charge=lit_c; lit_total+=lit_c
                e["tag"]=mask_share; e["lit_charge"]=lit_c
                row=[idx+1,ch,"literal",e["start"]+1,e["pos"],1,0,0,
                     r(charge+mask_share+header_share),0]
            else:
                ML,OF=e["match"]; charge=match_bits
                match_total+=charge; n_match+=1
                e["tag"]=mask_share; e["lit_charge"]=0
                row=[idx+1,ch,"match",e["start"]+1,e["pos"],ML,OF,
                     e["lb"],r(charge+mask_share+header_share),0]
            e["charge"]=charge; e["mask_share"]=mask_share
            e["header_share"]=header_share
            payload+=charge; cum+=charge+mask_share+header_share
            if collect:
                row[9]=r(cum); elems_out.append(row)
        B=header+payload
        dec_ok=True; covered=0; consumed=B
        if collect:
            out=[]
            for e in elems:
                if e["kind"]=="literal":
                    for _p,a in e["literals"]:
                        out.append(a); covered+=1
                else:
                    ML,D=e["match"]
                    if D>e["pos"] or D<=0:
                        dec_ok=False; break
                    for _ in range(ML):
                        out.append(out[-D]); covered+=1
            dec_ok=bool(dec_ok and out==tokens and covered==N
                        and consumed==B)
        attr={}; tok_contains={}; match_cov={}
        lit_counts=collections.Counter(lit_tokens)
        if collect:
            for e in elems:
                if e["kind"]=="literal":
                    span=[a for _p,a in e["literals"]]
                    share=((e["charge"]+e["mask_share"]
                            +e["header_share"])/len(span))
                    for a in span:
                        attr[a]=attr.get(a,0.0)+share
                else:
                    ML,D=e["match"]
                    span=tokens[e["start"]:e["start"]+ML]
                    share=((e["charge"]+e["mask_share"]
                            +e["header_share"])/ML)
                    for a in span:
                        match_cov[a]=match_cov.get(a,0)+1
                        attr[a]=attr.get(a,0.0)+share
                for a in set(span):
                    tok_contains[a]=tok_contains.get(a,0)+1
        n_lit_elem=n_items-n_match
        full_blocks=sum(1 for bs in block_sizes if bs==block_size)
        partial_blocks=n_blocks-full_blocks
        chunk_profile=[]
        for ch in range(n_chunks):
            celems=[e for e in elems if e["chunk"]==ch]
            cblocks=(len(celems)+block_size-1)//block_size if celems else 0
            cbits=(header_bits+8*cblocks
                   +sum(e["charge"] for e in celems))
            chunk_profile.append([ch,ch*chunk_size+1,
                min(N,(ch+1)*chunk_size),len(celems),
                sum(1 for e in celems if e["kind"]=="literal"),
                sum(1 for e in celems if e["kind"]=="match"),cbits])
        lb_cnt=collections.Counter(e["lb"] for e in elems
                                   if e["kind"]=="match")
        lb_dist=[[lb,lb_cnt.get(lb,0),
                  r(div(lb_cnt.get(lb,0),n_match))]
                 for lb in range(4,13)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=mask_total,
                    lit_payload_total=lit_total,
                    short_total=match_total,long_total=0,
                    n_short=full_blocks,n_long=partial_blocks,
                    n_blocks=n_blocks,block_size=block_size,
                    block_sizes=block_sizes,block_starts=block_starts,
                    n_chunks=n_chunks,chunk_profile=chunk_profile,
                    lb_dist=lb_dist,header_per_chunk=header_bits,
                    elems=elems_out,raw_elems=elems,parse=parse,
                    dec_ok=dec_ok,covered=covered,consumed=consumed,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=n_items,n_lit_elem=n_lit_elem,
                    n_lit=len(lit_tokens),n_match=n_match,
                    alpha=alpha,lit_lens=lit_lens)
    def _lzx_encode(tokens,W=32768,block_size=32768,min_match=2,
                    max_match=257,overlap=True,lazy=False,
                    tie_largest=False,repeat_ring=True,
                    lit_mode="huffman",header_excluded=False,
                    extra_plus1=False,no_matches=False,collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        alpha=sorted(fr); aidx={a:i for i,a in enumerate(alpha)}
        pair_pos={}
        for j in range(N-1):
            pair_pos.setdefault((tokens[j],tokens[j+1]),[]).append(j)
        def best_match(i,bs,be):
            pos=i-bs
            if pos<=0 or i+1>=be: return (0,0)
            maxell=min(max_match,be-i)
            maxof=min(W,pos)
            cand=pair_pos.get((tokens[i],tokens[i+1]),[])
            lo=_bisect4.bisect_left(cand,i-maxof)
            hi=_bisect4.bisect_left(cand,i)
            best_ell=0; best_dist=0
            rng=(range(lo,hi) if tie_largest else range(hi-1,lo-1,-1))
            for ci in rng:
                s=cand[ci]; dist=i-s
                if s<bs: continue
                cap=maxell if overlap else min(maxell,dist)
                if cap<2: continue
                ell=2
                while ell<cap and tokens[i+ell]==tokens[s+ell]:
                    ell+=1
                if ell>best_ell:
                    best_ell=ell; best_dist=dist
                    if best_ell>=maxell and not tie_largest: break
            return (best_ell,best_dist)
        def slot_of(OF,ring):
            # returns (slot,extra_bits,plain,aligned,new_ring,repeat)
            if repeat_ring:
                if OF==ring[0]:
                    return (0,0,0,0,list(ring),True)
                if OF==ring[1]:
                    return (1,0,0,0,[ring[1],ring[0],ring[2]],True)
                if OF==ring[2]:
                    return (2,0,0,0,[ring[2],ring[0],ring[1]],True)
            if OF==1:
                slot,e=3,0
            else:
                e=(OF-1).bit_length()  # floor(log2(OF-1))+1
                slot=3+e
            plain=e-3 if e>=3 else e
            aligned=3 if e>=3 else 0
            return (slot,e,plain,aligned,[OF,ring[0],ring[1]],False)
        n_blocks=(N+block_size-1)//block_size if N else 0
        parse=[]  # (start,block,kind,val,span,slot,lh,ls,extra,plain,aligned,repeat)
        for bl in range(n_blocks):
            bs=bl*block_size; be=min(N,bs+block_size); i=bs
            ring=[1,1,1]
            while i<be:
                ell,dist=((0,0) if no_matches
                          else best_match(i,bs,be))
                take=ell>=min_match
                if take and lazy and i+1<be:
                    nell,_nd=best_match(i+1,bs,be)
                    if nell>=min_match and nell>=ell+1:
                        take=False
                if take:
                    slot,e,plain,aligned,ring,rep=slot_of(dist,ring)
                    lh=min(ell-2,7)
                    ls=ell-10 if ell-2>=8 else -1
                    parse.append((i,bl,"match",(ell,dist),ell,slot,
                                  lh,ls,e,plain,aligned,rep))
                    i+=ell
                else:
                    parse.append((i,bl,"literal",tokens[i],1,-1,
                                  -1,-1,0,0,0,False))
                    i+=1
        # per-block Huffman lengths for main / length trees
        Wlit=max(1,clog2(V))
        block_items=collections.Counter(p[1] for p in parse)
        main_lens_by_block={}; len_lens_by_block={}
        block_headers=[]
        for bl in range(n_blocks):
            items=[p for p in parse if p[1]==bl]
            main_freq=collections.Counter()
            len_freq=collections.Counter()
            for p in items:
                if p[2]=="literal":
                    if lit_mode!="fixed":
                        main_freq[aidx[p[3]]]+=1
                else:
                    main_freq[V+p[5]*8+p[6]]+=1
                    if p[7]>=0: len_freq[p[7]]+=1
            main_lens_by_block[bl]=huffman_lengths(
                {s:float(c) for s,c in main_freq.items()})
            len_lens_by_block[bl]=huffman_lengths(
                {s:float(c) for s,c in len_freq.items()})
            hdr=0 if header_excluded else (
                24+4*len(main_freq)+4*len(len_freq))
            block_headers.append(hdr)
        header=sum(block_headers)
        elems=[]; elems_out=[]
        main_total=0; len_total=0; extra_total=0
        plain_total=0; aligned_total=0
        lit_main_total=0; match_main_total=0
        n_match=0; n_repeat=0; cum=0.0
        lit_lens={}
        for idx,p in enumerate(parse):
            st,bl,kind,val,span,slot,lh,ls,e,plain,aligned,rep=p
            hdr_share=(block_headers[bl]/block_items[bl]
                       if block_items[bl] else 0.0)
            if kind=="literal":
                if lit_mode=="fixed":
                    charge=Wlit
                else:
                    charge=main_lens_by_block[bl][aidx[val]]
                main_total+=charge; lit_main_total+=charge
                lit_lens[val]=charge
                e_out=dict(kind="literal",start=st,chunk=bl,
                           pos=st-bl*block_size,lb=0,
                           literals=[(st,val)],match=None,
                           slot=-1,lh=-1,ls=-1,extra=0,repeat=False)
                row=[idx+1,bl,"literal",st+1,1,0,-1,-1,0,
                     r(charge+hdr_share),0]
            else:
                ML,OF=val
                mlen=main_lens_by_block[bl][V+slot*8+lh]
                llen=(len_lens_by_block[bl][ls] if ls>=0 else 0)
                ex=e+(1 if (extra_plus1 and not rep) else 0)
                charge=mlen+llen+ex
                main_total+=mlen; match_main_total+=mlen
                len_total+=llen; extra_total+=ex
                plain_total+=plain+(1 if (extra_plus1 and not rep)
                                     else 0)
                aligned_total+=aligned
                n_match+=1; n_repeat+=1 if rep else 0
                e_out=dict(kind="match",start=st,chunk=bl,
                           pos=st-bl*block_size,lb=slot,
                           literals=[],match=(ML,OF),
                           slot=slot,lh=lh,ls=ls,extra=ex,
                           plain=plain,aligned=aligned,repeat=rep)
                row=[idx+1,bl,"match",st+1,ML,OF,slot,lh,ex,
                     r(charge+hdr_share),0]
            e_out["charge"]=charge; e_out["mask_share"]=0.0
            e_out["header_share"]=hdr_share
            e_out["tag"]=0.0
            e_out["lit_charge"]=charge if kind=="literal" else 0
            elems.append(e_out)
            cum+=charge+hdr_share
            if collect:
                row[10]=r(cum); elems_out.append(row)
        payload=main_total+len_total+extra_total
        B=header+payload
        dec_ok=True; covered=0; consumed=B
        if collect:
            out=[]; ring=[1,1,1]; cur_block=-1
            for e_out in elems:
                if e_out["chunk"]!=cur_block:
                    cur_block=e_out["chunk"]; ring=[1,1,1]
                if e_out["kind"]=="literal":
                    for _p,a in e_out["literals"]:
                        out.append(a); covered+=1
                else:
                    ML,OF=e_out["match"]
                    # resolve through ring: slot must map back to OF
                    if e_out["repeat"]:
                        if ring[e_out["slot"]]!=OF:
                            dec_ok=False; break
                    _s,_e,_pl,_al,ring,_rep=slot_of(OF,ring)
                    if _s!=e_out["slot"]:
                        dec_ok=False; break
                    if OF>e_out["pos"] or OF<=0:
                        dec_ok=False; break
                    for _ in range(ML):
                        out.append(out[-OF]); covered+=1
            dec_ok=bool(dec_ok and out==tokens and covered==N
                        and consumed==B)
        attr={}; tok_contains={}; match_cov={}
        lit_tokens=[a for e_out in elems
                    for _p,a in e_out["literals"]]
        lit_counts=collections.Counter(lit_tokens)
        if collect:
            for e_out in elems:
                if e_out["kind"]=="literal":
                    span=[a for _p,a in e_out["literals"]]
                else:
                    ML,D=e_out["match"]
                    span=tokens[e_out["start"]:e_out["start"]+ML]
                    for a in span:
                        match_cov[a]=match_cov.get(a,0)+1
                share=((e_out["charge"]+e_out["header_share"])
                       /len(span)) if span else 0.0
                for a in span:
                    attr[a]=attr.get(a,0.0)+share
                for a in set(span):
                    tok_contains[a]=tok_contains.get(a,0)+1
        n_items=len(elems); n_lit_elem=n_items-n_match
        block_sizes=[block_items.get(bl,0) for bl in range(n_blocks)]
        block_starts=[bl*block_size for bl in range(n_blocks)]
        block_profile=[]
        for bl in range(n_blocks):
            belems=[e_out for e_out in elems if e_out["chunk"]==bl]
            block_profile.append([bl,bl*block_size+1,
                min(N,(bl+1)*block_size),len(belems),
                sum(1 for x in belems if x["kind"]=="literal"),
                sum(1 for x in belems if x["kind"]=="match"),
                block_headers[bl]+sum(x["charge"] for x in belems)])
        matches=[e_out for e_out in elems if e_out["kind"]=="match"]
        def _dist(vals,denom,keys=None):
            cnt=collections.Counter(vals)
            ks=keys if keys is not None else sorted(cnt)
            return [[k,cnt.get(k,0),r(div(cnt.get(k,0),denom))]
                    for k in ks]
        slot_dist=_dist([x["slot"] for x in matches],n_match,
                        list(range(0,19)))
        lh_dist=_dist([x["lh"] for x in matches],n_match,
                      list(range(0,8)))
        ls_dist=_dist([x["ls"] for x in matches if x["ls"]>=0],
                      sum(1 for x in matches if x["ls"]>=0))
        extra_dist=_dist([x["extra"] for x in matches],n_match)
        main_len_dist=_dist(
            [main_lens_by_block[bl][s]
             for bl in range(n_blocks)
             for s in main_lens_by_block[bl]],
            sum(len(main_lens_by_block[bl])
                for bl in range(n_blocks)))
        len_len_dist=_dist(
            [len_lens_by_block[bl][s]
             for bl in range(n_blocks)
             for s in len_lens_by_block[bl]],
            sum(len(len_lens_by_block[bl])
                for bl in range(n_blocks)))
        distinct_main=sum(len(main_lens_by_block[bl])
                          for bl in range(n_blocks))
        distinct_len=sum(len(len_lens_by_block[bl])
                         for bl in range(n_blocks))
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=main_total,
                    lit_payload_total=len_total,
                    short_total=plain_total,long_total=aligned_total,
                    extra_total=extra_total,
                    lit_main_total=lit_main_total,
                    match_main_total=match_main_total,
                    n_short=n_repeat,n_long=n_match-n_repeat,
                    n_blocks=n_blocks,block_size=block_size,
                    block_sizes=block_sizes,block_starts=block_starts,
                    block_headers=block_headers,
                    n_chunks=n_blocks,chunk_profile=block_profile,
                    lb_dist=slot_dist,lh_dist=lh_dist,ls_dist=ls_dist,
                    extra_dist=extra_dist,
                    main_len_dist=main_len_dist,
                    len_len_dist=len_len_dist,
                    distinct_main=distinct_main,
                    distinct_len=distinct_len,
                    header_per_chunk=(block_headers[0]
                                      if block_headers else 0),
                    elems=elems_out,raw_elems=elems,parse=parse,
                    dec_ok=dec_ok,covered=covered,consumed=consumed,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=n_items,n_lit_elem=n_lit_elem,
                    n_lit=len(lit_tokens),n_match=n_match,
                    alpha=alpha,lit_lens=lit_lens)
    def _bzip2_encode(tokens,block_size=4096,group_size=50,
                      no_bwt=False,no_mtf=False,no_rle=False,
                      sentinel_first=False,header_excluded=False,
                      fixed_width=False,no_matches=False,collect=True):
        if no_matches: no_rle=True
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=max(1,clog2(V))
        SENT=chr(0)+"sentinel"
        n_blocks=(N+block_size-1)//block_size if N else 0
        def bwt_of(block,alpha):
            # alpha includes sentinel; returns (bwt symbols,primary)
            s=block+[SENT]; m=len(s)
            rank={a:i for i,a in enumerate(alpha)}
            ranks=[rank[t] for t in s]
            order=cyc_order(ranks)
            primary=order.index(0)
            return [s[i-1] for i in order],primary
        def run_symbols(L):
            # digits of L+1 excluding leading 1, LSB first
            v=L+1; digs=[]
            while v>1:
                digs.append(v&1); v>>=1
            return digs  # 0=RUNA,1=RUNB
        elems=[]; elems_out=[]
        block_headers=[]; block_starts=[]; block_sizes=[]
        block_profile=[]; primaries=[]
        tot_block_hdr=0; tot_selector=0; tot_table=0; tot_coded=0
        n_run_sym=0; n_runa=0; n_runb=0; n_nonzero=0; n_eob=0
        n_zero_runs=0; n_groups_tot=0; mtf_all=[]; zrun_lens=[]
        coded_sym_all=[]; huff_lens_all=[]
        lit_counts=collections.Counter(); lit_lens={}
        attr={}; tok_contains={}; match_cov={}
        cum=0.0; dec_ok=True; covered=0
        for bl in range(n_blocks):
            bs=bl*block_size; be=min(N,bs+block_size)
            block=tokens[bs:be]
            distinct=sorted(set(block))
            alpha=([SENT]+distinct if sentinel_first
                   else distinct+[SENT])
            A=len(alpha)
            if no_bwt:
                bwt=block+[SENT]; primary=-1
            else:
                bwt,primary=bwt_of(block,alpha)
            primaries.append(primary)
            # MTF
            if no_mtf:
                mtf=None
                coded=[alpha.index(s) for s in bwt]+[A]
                kinds=["nonzero"]*len(bwt)+["eob"]
                spans=[1]*len(bwt)+[0]
                starts=list(range(len(bwt)))+[len(bwt)]
                run_of=[0]*len(coded)
                alpha_coded=A+1; eob=A
            else:
                lst=list(alpha); mtf=[]
                for s in bwt:
                    j=lst.index(s); mtf.append(j)
                    if j: lst.insert(0,lst.pop(j))
                mtf_all.extend(mtf)
                coded=[]; kinds=[]; spans=[]; starts=[]; run_of=[]
                i=0
                while i<len(mtf):
                    if mtf[i]==0 and not no_rle:
                        j=i
                        while j<len(mtf) and mtf[j]==0: j+=1
                        L=j-i; zrun_lens.append(L); n_zero_runs+=1
                        digs=run_symbols(L)
                        for di,d in enumerate(digs):
                            coded.append(d)
                            kinds.append("runa" if d==0 else "runb")
                            spans.append(L if di==0 else 0)
                            starts.append(i); run_of.append(L)
                        i=j
                    elif mtf[i]==0:
                        coded.append(0); kinds.append("zero")
                        spans.append(1); starts.append(i)
                        run_of.append(1); i+=1
                    else:
                        coded.append(mtf[i]+1); kinds.append("nonzero")
                        spans.append(1); starts.append(i)
                        run_of.append(0); i+=1
                eob=A+1; coded.append(eob); kinds.append("eob")
                spans.append(0); starts.append(len(mtf)); run_of.append(0)
                alpha_coded=A+2
            coded_sym_all.extend(coded)
            cfreq=collections.Counter(coded)
            if fixed_width:
                fw=max(1,clog2(alpha_coded))
                lens={s:fw for s in cfreq}
            else:
                lens=pm_lengths({s:float(c) for s,c in cfreq.items()},20)
            huff_lens_all.extend(lens[s] for s in sorted(lens))
            n_groups=(len(coded)+group_size-1)//group_size
            n_groups_tot+=n_groups
            selector=3+15+n_groups
            table=5
            prev=lens.get(0,0)
            for s in range(alpha_coded):
                li=lens.get(s,0)
                table+=1+2*abs(li-prev); prev=li
            block_hdr=48+16+16*((A+15)//16)
            coded_bits=sum(lens[s] for s in coded)
            hdr_total=0 if header_excluded else block_hdr+selector+table
            block_headers.append(hdr_total)
            block_starts.append(bs); block_sizes.append(len(block))
            tot_block_hdr+=0 if header_excluded else block_hdr
            tot_selector+=0 if header_excluded else selector
            tot_table+=0 if header_excluded else table
            tot_coded+=coded_bits
            block_profile.append([bl,bs+1,be,len(coded),
                sum(1 for k in kinds if k in ("nonzero","eob","zero")),
                sum(1 for k in kinds if k in ("runa","runb")),
                hdr_total+coded_bits,A,primary,
                sum(1 for k in kinds if k=="runa")+sum(1 for k in kinds if k=="runb"),
                n_groups,block_hdr,selector,table,coded_bits])
            # decode check per block
            if collect:
                if no_mtf:
                    rec_bwt=[alpha[s] for s in coded[:-1]]
                    ok=(coded[-1]==eob and rec_bwt==bwt)
                    rec_mtf=None
                else:
                    rec_mtf=[]; idx=0; ok=True
                    while idx<len(coded):
                        s=coded[idx]
                        if s==eob:
                            if idx!=len(coded)-1: ok=False
                            break
                        if no_rle:
                            rec_mtf.append(0 if s==0 else s-1); idx+=1
                        elif s in (0,1):
                            # bijective: value accumulates
                            val=0; mult=1
                            while idx<len(coded) and coded[idx] in (0,1):
                                val+=(coded[idx]+1)*mult; mult*=2; idx+=1
                            rec_mtf.extend([0]*val)
                        else:
                            rec_mtf.append(s-1); idx+=1
                    lst2=list(alpha); rec_bwt=[]
                    for j in rec_mtf:
                        sym=lst2[j]; rec_bwt.append(sym)
                        if j: lst2.insert(0,lst2.pop(j))
                    ok=ok and rec_mtf==mtf and rec_bwt==bwt
                if no_bwt:
                    rec=rec_bwt[:-1] if rec_bwt and rec_bwt[-1]==SENT else []
                    ok=ok and rec==block
                else:
                    # inverse BWT via LF mapping
                    m=len(rec_bwt)
                    ranks_b=[alpha.index(s) for s in rec_bwt]
                    order_sorted=sorted(range(m),key=lambda x:ranks_b[x])
                    lf=[0]*m
                    for rank_i,row in enumerate(order_sorted):
                        lf[row]=rank_i
                    # standard: T[lf[i]] etc; reconstruct rotation primary
                    rec=[]; row=primary
                    for _ in range(m):
                        rec.append(rec_bwt[row]); row=lf[row]
                    rec=list(reversed(rec))
                    ok=ok and rec==block+[SENT]
                dec_ok=bool(dec_ok and ok)
                covered+=len(block)
            hdr_share_pos=(hdr_total/len(block)) if block else 0.0
            # position charges for attr: symbol covering BWT pos
            pos_charge=[0.0]*len(bwt)
            for ci,s in enumerate(coded):
                if kinds[ci] in ("runa","runb"):
                    L=run_of[ci]
                    # total run bits split evenly: sum lens of run syms
                    pass
            # compute run bit totals
            ci=0
            while ci<len(coded):
                if kinds[ci] in ("runa","runb"):
                    j=ci; bits=0
                    while j<len(coded) and kinds[j] in ("runa","runb"):
                        bits+=lens[coded[j]]; j+=1
                    L=run_of[ci]
                    for p in range(starts[ci],starts[ci]+L):
                        if p<len(pos_charge):
                            pos_charge[p]=bits/L if L else 0.0
                    ci=j
                else:
                    if starts[ci]<len(pos_charge):
                        pos_charge[starts[ci]]=float(lens[coded[ci]])
                    ci+=1
            if collect:
                seen_sym={}
                for p,sym in enumerate(bwt):
                    if sym==SENT: continue
                    attr[sym]=attr.get(sym,0.0)+pos_charge[p]+hdr_share_pos
                # tok_contains: coded symbols covering type
                for ci2,s in enumerate(coded):
                    if kinds[ci2]=="eob": continue
                    cov=bwt[starts[ci2]:starts[ci2]+max(spans[ci2],0)]
                    if kinds[ci2] in ("runa","runb") and spans[ci2]==0:
                        # subsequent run symbols cover same run
                        cov=bwt[starts[ci2]:starts[ci2]+run_of[ci2]]
                    for a in set(cov):
                        if a!=SENT:
                            tok_contains[a]=tok_contains.get(a,0)+1
                    if kinds[ci2] in ("runa","runb","zero"):
                        for a in cov:
                            if a!=SENT:
                                match_cov[a]=match_cov.get(a,0)+1
            for ci,s in enumerate(coded):
                kind=kinds[ci]; charge=lens[s]
                is_run=kind in ("runa","runb")
                if kind=="runa": n_runa+=1
                if kind=="runb": n_runb+=1
                if is_run: n_run_sym+=1
                if kind=="nonzero": n_nonzero+=1
                if kind=="eob": n_eob+=1
                # literal identifier for nonzero/zero positions
                lit_tok=None
                if kind in ("nonzero","zero") and starts[ci]<len(bwt):
                    lit_tok=bwt[starts[ci]]
                    if lit_tok!=SENT:
                        lit_counts[lit_tok]+=1
                        lit_lens[lit_tok]=charge
                e_out=dict(kind=("match" if is_run else "literal"),
                           start=bs+starts[ci],chunk=bl,
                           pos=starts[ci],lb=s,
                           literals=([(bs+starts[ci],lit_tok)]
                                     if lit_tok is not None
                                     and lit_tok!=SENT else []),
                           match=((run_of[ci],s) if is_run else None),
                           slot=s,lh=(run_of[ci] if is_run else -1),
                           ls=-1,extra=0,repeat=False,
                           sym_kind=kind,span=spans[ci])
                e_out["charge"]=charge; e_out["mask_share"]=0.0
                e_out["header_share"]=(hdr_total/len(coded)
                                       if coded else 0.0)
                e_out["tag"]=0.0
                e_out["lit_charge"]=charge if not is_run else 0
                elems.append(e_out)
                cum+=charge+e_out["header_share"]
                if collect:
                    row=[len(elems),bl,kind,bs+starts[ci]+1,
                         spans[ci],s,charge,
                         r(charge+e_out["header_share"]),r(cum)]
                    elems_out.append(row)
        header=tot_block_hdr+tot_selector+tot_table
        payload=tot_coded; B=header+payload
        if collect:
            dec_ok=bool(dec_ok and covered==N)
        n_items=len(elems)
        def _dist(vals,denom,keys=None):
            cnt=collections.Counter(vals)
            ks=keys if keys is not None else sorted(cnt)
            return [[k,cnt.get(k,0),r(div(cnt.get(k,0),denom))]
                    for k in ks]
        run_bits=sum(e["charge"] for e in elems if e["kind"]=="match")
        lit_bits=sum(e["charge"] for e in elems if e["kind"]=="literal")
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=tot_block_hdr,
                    lit_payload_total=tot_selector,
                    short_total=tot_table,long_total=tot_coded,
                    extra_total=tot_coded,
                    lit_main_total=lit_bits,
                    match_main_total=run_bits,
                    n_short=n_runa,n_long=n_runb,
                    n_blocks=n_blocks,block_size=block_size,
                    block_sizes=block_sizes,block_starts=block_starts,
                    block_headers=block_headers,
                    n_chunks=n_blocks,chunk_profile=block_profile,
                    lb_dist=_dist(mtf_all,len(mtf_all)),
                    lh_dist=_dist(zrun_lens,len(zrun_lens)),
                    ls_dist=_dist(coded_sym_all,len(coded_sym_all)),
                    extra_dist=_dist(huff_lens_all,len(huff_lens_all)),
                    main_len_dist=_dist(
                        [e["charge"] for e in elems],n_items),
                    len_len_dist=_dist(
                        [len(p) for p in [block_profile]],n_blocks),
                    distinct_main=len(set(coded_sym_all)),
                    distinct_len=n_groups_tot,
                    header_per_chunk=(block_headers[0]
                                      if block_headers else 0),
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=n_items,n_lit_elem=n_items-n_run_sym,
                    n_lit=sum(lit_counts.values()),n_match=n_run_sym,
                    alpha=sorted(fr),lit_lens=lit_lens,
                    primaries=primaries,mtf_all=mtf_all,
                    zrun_lens=zrun_lens,n_zero_runs=n_zero_runs,
                    n_nonzero=n_nonzero,n_eob=n_eob,
                    n_groups=n_groups_tot)

    def _xz_encode(tokens,chunk_size=4096,W=4096,min_match=2,
                   max_match=273,overlap=True,lazy=False,
                   tie_largest=False,no_rep=False,
                   dict_reset_every=False,no_props_reset=False,
                   unc_only=False,lzma_only=False,
                   container_excluded=False,
                   index_footer_check_excluded=False,
                   header_excluded=False,literal_no_plus2=False,
                   no_matches=False,collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        lit_charge=(0 if literal_no_plus2 else 2)+Wlit
        pair_pos={}
        for j in range(N-1):
            pair_pos.setdefault((tokens[j],tokens[j+1]),[]).append(j)
        def best_match(i,bs,be):
            pos=i-bs
            if pos<=0 or i+1>=be: return (0,0)
            maxell=min(max_match,be-i); maxof=min(W,pos)
            cand=pair_pos.get((tokens[i],tokens[i+1]),[])
            lo=_bisect4.bisect_left(cand,i-maxof)
            hi=_bisect4.bisect_left(cand,i)
            best_ell=0; best_dist=0
            rng=(range(lo,hi) if tie_largest
                 else range(hi-1,lo-1,-1))
            for ci in rng:
                s=cand[ci]; dist=i-s
                if s<bs: continue
                cap=maxell if overlap else min(maxell,dist)
                if cap<min_match: continue
                ell=2
                while ell<cap and tokens[i+ell]==tokens[s+ell]:
                    ell+=1
                if ell>best_ell:
                    best_ell=ell; best_dist=dist
                    if best_ell>=maxell and not tie_largest: break
            return (best_ell,best_dist)
        n_chunks=(N+chunk_size-1)//chunk_size if N else 0
        chunks=[]  # per chunk dict
        for ch in range(n_chunks):
            bs=ch*chunk_size; be=min(N,bs+chunk_size)
            ring=[]; toks=[]; i=bs
            while i<be:
                ell,dist=((0,0) if no_matches
                          else best_match(i,bs,be))
                take=ell>=min_match
                if take and lazy and i+1<be:
                    nell,_nd=best_match(i+1,bs,be)
                    if nell>=min_match and nell>=ell+1:
                        take=False
                if take:
                    if (not no_rep) and dist in ring:
                        slot=ring.index(dist); kind="rep"
                        charge=4+clog2(ell)
                    else:
                        slot=-1; kind="explicit"
                        charge=20+clog2(ell)
                    ring=[dist]+[d for d in ring if d!=dist]
                    ring=ring[:4]
                    toks.append(dict(kind=kind,start=i,chunk=ch,
                                     span=ell,ml=ell,of=dist,
                                     slot=slot,charge=charge))
                    i+=ell
                else:
                    toks.append(dict(kind="literal",start=i,
                                     chunk=ch,span=1,ml=0,of=0,
                                     slot=-1,charge=lit_charge,
                                     tok=tokens[i]))
                    i+=1
            props=8 if (ch==0 or not no_props_reset) else 0
            lzma_hdr=8+16+16+props
            lzma_payload=sum(t["charge"] for t in toks)+32
            unc_hdr=8+16; unc_payload=(be-bs)*Wlit
            if unc_only:
                choice=1
            elif lzma_only:
                choice=0
            else:
                choice=1 if (unc_hdr+unc_payload
                             <lzma_hdr+lzma_payload) else 0
            if dict_reset_every or ch==0:
                reset=2
            elif no_props_reset:
                reset=0
            else:
                reset=1
            chunks.append(dict(ch=ch,bs=bs,be=be,toks=toks,
                               choice=choice,reset=reset,
                               lzma_hdr=lzma_hdr,
                               lzma_payload=lzma_payload,
                               unc_hdr=unc_hdr,
                               unc_payload=unc_payload,
                               hdr=(unc_hdr if choice else lzma_hdr),
                               payload=(unc_payload if choice
                                        else lzma_payload)))
        chunk_hdr_total=sum(c["hdr"] for c in chunks)
        payload=sum(c["payload"] for c in chunks)
        chunk_bits=chunk_hdr_total+payload
        stream_hdr=96; footer=96; block_hdr=64; end_ctrl=8
        padding=(-(block_hdr+chunk_bits+end_ctrl))%32
        check=64
        def varint_bits(v):
            bits=max(1,int(v).bit_length())
            return 8*((bits+6)//7)
        unpadded=(block_hdr+chunk_bits+end_ctrl+check+7)//8
        index_body=8+varint_bits(1)+varint_bits(unpadded) \
            +varint_bits(N)
        index_pad=(-index_body)%32
        index_bits=index_body+index_pad+32
        B=(stream_hdr+block_hdr+chunk_bits+end_ctrl+padding
           +check+index_bits+footer)
        control_total=stream_hdr+footer
        lit_payload_total=block_hdr+chunk_hdr_total+end_ctrl
        short_total=padding+check
        long_total=index_bits
        if container_excluded:
            B=chunk_bits+end_ctrl
            control_total=0; lit_payload_total=chunk_hdr_total+end_ctrl
            short_total=0; long_total=0
        elif index_footer_check_excluded:
            B=B-index_bits-footer-check
            control_total=stream_hdr; short_total=padding
            long_total=0
        elif header_excluded:
            B=B-stream_hdr-block_hdr-chunk_hdr_total
            control_total=footer
            lit_payload_total=end_ctrl
        header=B-payload
        elems=[]; elems_out=[]
        lit_counts=collections.Counter(); lit_lens={}
        attr={}; tok_contains={}; match_cov={}
        mlens=[]; odists=[]; rep_slots=[]
        n_lit=0; n_rep=0; n_explicit=0; cov_lit=0
        lit_bits=0; rep_bits=0; explicit_bits=0; end_bits=0
        fixed=header-chunk_hdr_total
        dec_ok=True; covered=0
        # count elems first for hdr share
        n_elem=sum(1 if c["choice"] else len(c["toks"])
                   for c in chunks)
        hdr_share=(header/n_elem if n_elem else 0.0)
        cum=0.0
        chunk_profile=[]; block_starts=[]; block_headers=[]
        block_sizes=[]
        for c in chunks:
            bs,be=c["bs"],c["be"]; positions=be-bs
            block_starts.append(bs); block_sizes.append(positions)
            block_headers.append(c["hdr"]+(fixed if c["ch"]==0
                                           else 0))
            ctoks=c["toks"]
            c_lit=sum(1 for t in ctoks if t["kind"]=="literal")
            c_rep=sum(1 for t in ctoks if t["kind"]=="rep")
            c_exp=sum(1 for t in ctoks if t["kind"]=="explicit")
            c_covlit=(positions if c["choice"] else c_lit)
            c_covmatch=(0 if c["choice"]
                        else sum(t["ml"] for t in ctoks
                                 if t["kind"]!="literal"))
            savings_unc=((c["unc_hdr"]+c["unc_payload"])
                         -(c["hdr"]+c["payload"]))
            chunk_profile.append(
                [c["ch"],bs+1,be,
                 1 if c["choice"] else len(ctoks),positions,
                 c["choice"],c["reset"],c["hdr"],c["payload"],
                 savings_unc,c_lit,c_rep,c_exp,c_covlit,
                 c_covmatch])
            if collect:
                # decode chunk
                if c["choice"]:
                    rec=list(tokens[bs:be])
                else:
                    rec=[]
                    for t in ctoks:
                        if t["kind"]=="literal":
                            rec.append(t["tok"])
                        else:
                            for k in range(t["ml"]):
                                rec.append(rec[len(rec)-t["of"]])
                dec_ok=bool(dec_ok and rec==tokens[bs:be])
                covered+=positions
            end_c=0 if c["choice"] else 32
            end_bits+=end_c
            pos_extra=((c["hdr"]+end_c)/positions
                       if positions else 0.0) \
                +(fixed/N if N else 0.0)
            if c["choice"]:
                charge=c["payload"]
                e_out=dict(kind="literal",start=bs,chunk=c["ch"],
                           pos=0,lb=-1,span=positions,match=None,
                           slot=-1,lh=-1,ls=-1,extra=0,
                           repeat=False,sym_kind="uncompressed",
                           literals=[(bs+k,tokens[bs+k])
                                     for k in range(positions)])
                e_out["charge"]=charge; e_out["mask_share"]=0.0
                e_out["header_share"]=hdr_share; e_out["tag"]=0.0
                e_out["lit_charge"]=charge
                elems.append(e_out); cum+=charge+hdr_share
                n_lit+=1; cov_lit+=positions; lit_bits+=charge
                if collect:
                    elems_out.append(
                        [len(elems),c["ch"],"uncompressed",bs+1,
                         positions,positions,charge,
                         r(charge+hdr_share),r(cum)])
                    for k in range(positions):
                        a=tokens[bs+k]
                        attr[a]=attr.get(a,0.0)+Wlit+pos_extra
                        lit_counts[a]+=1; lit_lens[a]=Wlit
                    for a in set(tokens[bs:be]):
                        tok_contains[a]=tok_contains.get(a,0)+1
                continue
            for t in ctoks:
                kind=t["kind"]; charge=t["charge"]
                if kind=="literal":
                    n_lit+=1; cov_lit+=1; lit_bits+=charge
                    lit_counts[t["tok"]]+=1
                    lit_lens[t["tok"]]=charge
                    e_out=dict(kind="literal",start=t["start"],
                               chunk=c["ch"],pos=t["start"]-bs,
                               lb=-1,span=1,match=None,slot=-1,
                               lh=-1,ls=-1,extra=0,repeat=False,
                               sym_kind="literal",
                               literals=[(t["start"],t["tok"])])
                    detail=t["tok"]
                else:
                    mlens.append(t["ml"]); odists.append(t["of"])
                    if kind=="rep":
                        n_rep+=1; rep_bits+=charge
                        rep_slots.append(t["slot"])
                    else:
                        n_explicit+=1; explicit_bits+=charge
                    e_out=dict(kind="match",start=t["start"],
                               chunk=c["ch"],pos=t["start"]-bs,
                               lb=t["slot"],span=t["ml"],
                               match=(t["ml"],t["of"]),
                               slot=t["slot"],lh=t["ml"],ls=t["of"],
                               extra=0,repeat=(kind=="rep"),
                               sym_kind=kind,literals=[])
                    detail=[t["ml"],t["of"],t["slot"]]
                e_out["charge"]=charge; e_out["mask_share"]=0.0
                e_out["header_share"]=hdr_share; e_out["tag"]=0.0
                e_out["lit_charge"]=(charge if kind=="literal"
                                     else 0)
                elems.append(e_out); cum+=charge+hdr_share
                if collect:
                    elems_out.append(
                        [len(elems),c["ch"],kind,t["start"]+1,
                         t["span"],detail,charge,
                         r(charge+hdr_share),r(cum)])
                    cov=tokens[t["start"]:t["start"]+t["span"]]
                    per=charge/t["span"] if t["span"] else 0.0
                    for a in cov:
                        attr[a]=attr.get(a,0.0)+per+pos_extra
                    for a in set(cov):
                        tok_contains[a]=tok_contains.get(a,0)+1
                    if kind!="literal":
                        for a in cov:
                            match_cov[a]=match_cov.get(a,0)+1
        if collect:
            dec_ok=bool(dec_ok and covered==N)
        n_match=n_rep+n_explicit
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=lit_payload_total,
                    short_total=short_total,long_total=long_total,
                    extra_total=payload,
                    lit_main_total=lit_bits,
                    match_main_total=rep_bits+explicit_bits,
                    n_short=n_rep,n_long=n_explicit,
                    n_blocks=n_chunks,block_size=chunk_size,
                    block_sizes=block_sizes,
                    block_starts=block_starts,
                    block_headers=block_headers,
                    n_chunks=n_chunks,chunk_profile=chunk_profile,
                    lb_dist=_dist(rep_slots,len(rep_slots)),
                    lh_dist=_dist(mlens,len(mlens)),
                    ls_dist=_dist(odists,len(odists)),
                    extra_dist=_dist([c["payload"]
                                      for c in chunks],n_chunks),
                    main_len_dist=_dist(
                        [e["charge"] for e in elems],n_elem),
                    len_len_dist=_dist(
                        [c["hdr"] for c in chunks],n_chunks),
                    distinct_main=len(set(odists)),
                    distinct_len=len(set(mlens)),
                    header_per_chunk=(block_headers[0]
                                      if block_headers else 0),
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=n_elem,n_lit_elem=n_lit,
                    n_lit=n_lit,n_match=n_match,
                    alpha=sorted(fr),lit_lens=lit_lens,
                    mlens=mlens,odists=odists,
                    rep_slots=rep_slots,cov_lit=cov_lit,
                    n_unc_chunks=sum(c["choice"] for c in chunks),
                    n_lzma_chunks=sum(1-c["choice"]
                                      for c in chunks),
                    stream_total=stream_hdr+footer,
                    block_hdr=block_hdr,
                    chunk_hdr_total=chunk_hdr_total,
                    end_ctrl=end_ctrl,padding=padding,
                    check=check,index_bits=index_bits,
                    footer=footer,end_bits=end_bits,
                    rep_bits=rep_bits,explicit_bits=explicit_bits,
                    overhead=header)

    _LEN_BASE=[3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258]
    _LEN_EXTRA=[0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,0]
    _DIST_BASE=[1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577]
    _DIST_EXTRA=[0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11,12,12,13,13]
    def _len_sym(ml):
        for i in range(28,-1,-1):
            if ml>=_LEN_BASE[i]:
                return 257+i,_LEN_EXTRA[i]
        return 257,0
    def _dist_sym(of):
        for i in range(29,-1,-1):
            if of>=_DIST_BASE[i]:
                return i,_DIST_EXTRA[i]
        return 0,0
    def _zip_encode(tokens,W=32768,min_match=3,max_match=258,
                     overlap=True,lazy=False,tie_largest=False,
                     mode="dynamic",container_excluded=False,
                     header_excluded=False,trailer_excluded=False,
                     table_excluded=False,member_size=None,
                     fname_extra=0,fdict=False,flevel=2,cinfo=7,no_matches=False,collect=True,
                     local_excluded=False,cd_excluded=False,
                     eocd_excluded=False,extra_per_entry=0,
                     extra_once=0,container_override=None):
        tokens=list(tokens); N=len(tokens)
        W=min(W,1<<(cinfo+8))
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); aidx={a:i for i,a in enumerate(alpha)}
        pair_pos={}
        for j in range(N-1):
            pair_pos.setdefault((tokens[j],tokens[j+1]),[]).append(j)
        def best_match(i,bs,be):
            if i<=bs or i+1>=be: return (0,0)
            maxell=min(max_match,be-i)
            cand=pair_pos.get((tokens[i],tokens[i+1]),[])
            lo=_bisect4.bisect_left(cand,max(bs,i-W,i-32768))
            hi=_bisect4.bisect_left(cand,i)
            best_ell=0; best_dist=0
            rng=(range(lo,hi) if tie_largest
                 else range(hi-1,lo-1,-1))
            for ci in rng:
                s=cand[ci]; dist=i-s
                if dist>32768: continue
                cap=maxell if overlap else min(maxell,dist)
                if cap<min_match: continue
                ell=2
                while ell<cap and tokens[i+ell]==tokens[s+ell]:
                    ell+=1
                if ell>best_ell:
                    best_ell=ell; best_dist=dist
                    if best_ell>=maxell and not tie_largest: break
            return (best_ell,best_dist)
        def split_ml(ell):
            parts=[]
            while ell>258:
                take=258 if ell-258>=3 else ell-3
                parts.append(take); ell-=take
            if ell>=3: parts.append(ell)
            return parts
        ms=member_size or (N if N else 1)
        members=[]
        for bs in range(0,N,ms) if N else [0]:
            be=min(N,bs+ms)
            toks=[]; i=bs
            while i<be:
                ell,dist=((0,0) if (no_matches or mode in
                          ("stored","static"))
                          else best_match(i,bs,be))
                take=ell>=max(min_match,3)
                if take and lazy and i+1<be:
                    nell,_nd=best_match(i+1,bs,be)
                    if nell>=max(min_match,3) and nell>=ell+1:
                        take=False
                if take:
                    for part in split_ml(ell):
                        toks.append(dict(kind="match",start=i,
                                         span=part,ml=part,of=dist))
                    i+=ell
                else:
                    toks.append(dict(kind="literal",start=i,span=1,
                                     ml=0,of=0,tok=tokens[i]))
                    i+=1
            members.append((bs,be,toks))
        # per-member Huffman / charges
        B=0; payload=0; header_total=0
        control_total=0; lit_payload_total=0; short_total=0
        elems=[]; elems_out=[]; chunk_profile=[]
        lit_counts=collections.Counter(); lit_lens={}
        attr={}; tok_contains={}; match_cov={}
        mlens=[]; odists=[]; len_syms=[]; dist_syms=[]
        rle_syms=[]; huff_lens_used=[]; extra_bits_list=[]
        n_lit=0; n_match=0; n_short=0; n_long=0; cov_lit=0
        lit_bits=0; match_bits=0; eob_bits_total=0
        dec_ok=True; covered=0
        n_elem=sum(len(t) for _,_,t in members)
        # first pass charges to get header for share
        member_data=[]
        for bs,be,toks in members:
            positions=be-bs
            if mode=="stored":
                block_hdr=3; table=32; pad=(-3)%8
                tok_bits=positions*Wlit; eob=0
                ll_lens={}; d_lens={}
                for t in toks: t["charge"]=Wlit
            else:
                ll_freq={s:0 for s in range(286)}
                d_freq={s:0 for s in range(30)}
                for t in toks:
                    if t["kind"]=="literal":
                        ll_freq[aidx[t["tok"]]]+=1
                    else:
                        ls,le=_len_sym(t["ml"]); ds,de=_dist_sym(t["of"])
                        t["lsym"]=ls; t["lextra"]=le
                        t["dsym"]=ds; t["dextra"]=de
                        ll_freq[ls]+=1; d_freq[ds]+=1
                ll_freq[256]=1
                if mode=="fixed":
                    ll_lens={s:(8 if s<144 else 9 if s<256 else
                                7 if s<280 else 8)
                             for s in range(286)}
                    d_lens={s:5 for s in range(30)}
                    block_hdr=3; table=0; rle=[]
                else:
                    ll_lens=_pm_lengths_alpha(list(range(286)),
                                              ll_freq,15)
                    d_lens=_pm_lengths_alpha(list(range(30)),
                                             d_freq,15)
                    seq_lens=([ll_lens[s] for s in range(286)]
                              +[d_lens[s] for s in range(30)])
                    rle=[]; j=0
                    while j<len(seq_lens):
                        v=seq_lens[j]; run=1
                        while (j+run<len(seq_lens)
                               and seq_lens[j+run]==v):
                            run+=1
                        if v==0 and run>=11:
                            take=min(run,138)
                            rle.append((18,7)); j+=take
                        elif v==0 and run>=3:
                            take=min(run,10)
                            rle.append((17,3)); j+=take
                        elif j>0 and run>=3:
                            # first emitted literally below via
                            # handling: emit one literal then repeats
                            rle.append((v,0)); j+=1; run-=1
                            while run>=3:
                                take=min(run,6)
                                rle.append((16,2)); j+=take
                                run-=take
                            for _ in range(run):
                                rle.append((v,0)); j+=1
                        else:
                            rle.append((v,0)); j+=1
                    cl_freq={s:0 for s in range(19)}
                    for s,_e in rle: cl_freq[s]+=1
                    cl_lens=_pm_lengths_alpha(list(range(19)),
                                              cl_freq,7)
                    table=sum(cl_lens[s]+e for s,e in rle)
                    block_hdr=3+5+5+4+19*3
                tok_bits=0
                for t in toks:
                    if t["kind"]=="literal":
                        t["charge"]=ll_lens[aidx[t["tok"]]]
                    else:
                        t["charge"]=(ll_lens[t["lsym"]]+t["lextra"]
                                     +d_lens[t["dsym"]]
                                     +t["dextra"])
                    tok_bits+=t["charge"]
                eob=ll_lens[256]
                pad=(-(block_hdr+table+tok_bits+eob))%8
            # ZIP container per entry: local header+name
            # (30+11)*8=328, central directory+name
            # (46+11)*8=456; EOCD 22*8=176 once (below).
            if container_override is not None:
                m_control=container_override
            else:
                m_control=((0 if (local_excluded or header_excluded)
                            else 328)
                           +(0 if (cd_excluded or trailer_excluded)
                             else 456)
                           +extra_per_entry)
            if container_excluded:
                mB=block_hdr+table+tok_bits+eob+pad
                m_control=0; m_litpay=block_hdr+table
                m_short=pad
            else:
                mB=m_control+block_hdr+table+tok_bits+eob+pad
                m_litpay=block_hdr+table; m_short=pad
                if table_excluded:
                    mB-=table; m_litpay-=table
            member_data.append(dict(bs=bs,be=be,toks=toks,
                block_hdr=block_hdr,table=table,pad=pad,
                tok_bits=tok_bits,eob=eob,B=mB,
                payload=tok_bits+eob,control=m_control,
                litpay=m_litpay,short=m_short,
                ll_lens=ll_lens,d_lens=d_lens,
                rle=(rle if mode not in ("stored","fixed")
                     else [])))
            B+=mB; payload+=tok_bits+eob
            control_total+=m_control; lit_payload_total+=m_litpay
            short_total+=m_short; eob_bits_total+=eob
        if (not container_excluded and container_override is None
                and not eocd_excluded and not trailer_excluded):
            B+=176; control_total+=176
        if not container_excluded:
            B+=extra_once; control_total+=extra_once
        header=B-payload
        hdr_share=(header/n_elem if n_elem else 0.0)
        cum=0.0
        for mi,md in enumerate(member_data):
            bs,be,toks=md["bs"],md["be"],md["toks"]
            positions=be-bs
            c_lit=sum(1 for t in toks if t["kind"]=="literal")
            c_match=len(toks)-c_lit
            c_covmatch=sum(t["ml"] for t in toks
                           if t["kind"]=="match")
            chunk_profile.append(
                [mi,bs+1,be,len(toks),positions,0,0,
                 md["block_hdr"]+md["table"],md["payload"],
                 (8+8*positions)-md["B"],c_lit,c_match,0,
                 c_lit,c_covmatch])
            if collect:
                rec=[]
                for t in toks:
                    if t["kind"]=="literal":
                        rec.append(t["tok"])
                    else:
                        for k in range(t["ml"]):
                            rec.append(rec[len(rec)-t["of"]])
                dec_ok=bool(dec_ok and rec==tokens[bs:be])
                covered+=positions
            pos_extra=((header+eob_bits_total)/N if N else 0.0)
            for s,_e in md["rle"]: rle_syms.append(s)
            if md["ll_lens"]:
                huff_lens_used += [md["ll_lens"][s]
                                   for s in range(286)
                                   if md["ll_lens"][s]>0]
            for t in toks:
                kind=t["kind"]; charge=t["charge"]
                if kind=="literal":
                    n_lit+=1; cov_lit+=1; lit_bits+=charge
                    lit_counts[t["tok"]]+=1
                    lit_lens[t["tok"]]=charge
                    detail=t["tok"]
                    e_out=dict(kind="literal",start=t["start"],
                               chunk=mi,pos=t["start"]-bs,lb=-1,
                               span=1,match=None,slot=-1,lh=-1,
                               ls=-1,extra=0,repeat=False,
                               sym_kind="literal",
                               literals=[(t["start"],t["tok"])])
                else:
                    n_match+=1; match_bits+=charge
                    mlens.append(t["ml"]); odists.append(t["of"])
                    if t["ml"]<=10: n_short+=1
                    else: n_long+=1
                    if "lsym" in t:
                        len_syms.append(t["lsym"])
                        dist_syms.append(t["dsym"])
                        extra_bits_list.append(t["lextra"]
                                               +t["dextra"])
                    detail=[t["ml"],t["of"],t.get("lsym",-1),
                            t.get("dsym",-1)]
                    e_out=dict(kind="match",start=t["start"],
                               chunk=mi,pos=t["start"]-bs,
                               lb=t.get("lsym",-1),span=t["ml"],
                               match=(t["ml"],t["of"]),
                               slot=t.get("dsym",-1),lh=t["ml"],
                               ls=t["of"],
                               extra=t.get("lextra",0)
                                     +t.get("dextra",0),
                               repeat=False,sym_kind="match",
                               literals=[])
                e_out["charge"]=charge; e_out["mask_share"]=0.0
                e_out["header_share"]=hdr_share; e_out["tag"]=0.0
                e_out["lit_charge"]=(charge if kind=="literal"
                                     else 0)
                elems.append(e_out); cum+=charge+hdr_share
                if collect:
                    elems_out.append(
                        [len(elems),mi,kind,t["start"]+1,
                         t["span"],detail,charge,
                         r(charge+hdr_share),r(cum)])
                    cov=tokens[t["start"]:t["start"]+t["span"]]
                    per=charge/t["span"] if t["span"] else 0.0
                    for a in cov:
                        attr[a]=attr.get(a,0.0)+per+pos_extra
                    for a in set(cov):
                        tok_contains[a]=tok_contains.get(a,0)+1
                    if kind!="literal":
                        for a in cov:
                            match_cov[a]=match_cov.get(a,0)+1
        if collect:
            dec_ok=bool(dec_ok and covered==N)
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=lit_payload_total,
                    short_total=short_total,long_total=0,
                    extra_total=payload,
                    lit_main_total=lit_bits,
                    match_main_total=match_bits,
                    n_short=n_short,n_long=n_long,
                    n_blocks=len(member_data),
                    block_size=ms,
                    block_sizes=[md["be"]-md["bs"]
                                 for md in member_data],
                    block_starts=[md["bs"] for md in member_data],
                    block_headers=[md["block_hdr"]+md["table"]
                                   +md["control"]
                                   for md in member_data],
                    n_chunks=len(member_data),
                    chunk_profile=chunk_profile,
                    lb_dist=_dist(len_syms,len(len_syms)),
                    lh_dist=_dist(mlens,len(mlens)),
                    ls_dist=_dist(dist_syms,len(dist_syms)),
                    extra_dist=_dist(rle_syms,len(rle_syms)),
                    main_len_dist=_dist(
                        [e["charge"] for e in elems],n_elem),
                    len_len_dist=_dist(huff_lens_used,
                                       len(huff_lens_used)),
                    distinct_main=len(set(dist_syms)),
                    distinct_len=len(set(len_syms)),
                    header_per_chunk=(member_data[0]["block_hdr"]
                                      +member_data[0]["table"]
                                      if member_data else 0),
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=n_elem,n_lit_elem=n_lit,
                    n_lit=n_lit,n_match=n_match,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=mlens,odists=odists,
                    rep_slots=[],cov_lit=cov_lit,
                    n_unc_chunks=0,
                    n_lzma_chunks=len(member_data),
                    eob_bits=eob_bits_total,
                    table_total=sum(md["table"]
                                    for md in member_data),
                    block_hdr_total=sum(md["block_hdr"]
                                        for md in member_data),
                    padding=short_total,
                    container_bytes=[30,11,46,11,22],
                    overhead=header)
    def _u64_7z(n):
        n=int(n)
        if n<0x80: return 1
        if n<0x4000: return 2
        if n<0x200000: return 3
        if n<0x10000000: return 4
        return min(9,5+(max(0,n.bit_length()-28)+7)//8)
    def _7z_encode(tokens,W=4096,chunk_size=4096,min_match=2,
                   max_match=273,overlap=True,lazy=False,
                   tie_largest=False,no_rep=False,no_matches=False,
                   coder="lzma2",solid=False,nonsolid=False,
                   encoded_header=False,signature_excluded=False,
                   metadata_excluded=False,name_mode="primary",
                   timestamps=False,container_excluded=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        lit_charge=2+Wlit
        pair_pos={}
        for j in range(N-1):
            pair_pos.setdefault((tokens[j],tokens[j+1]),[]).append(j)
        def best_match(i,bs,be):
            pos=i-bs
            if pos<=0 or i+1>=be: return (0,0)
            maxell=min(max_match,be-i); maxof=min(W,pos)
            cand=pair_pos.get((tokens[i],tokens[i+1]),[])
            lo=_bisect4.bisect_left(cand,i-maxof)
            hi=_bisect4.bisect_left(cand,i)
            best_ell=0; best_dist=0
            rng=(range(lo,hi) if tie_largest
                 else range(hi-1,lo-1,-1))
            for ci in rng:
                s=cand[ci]; dist=i-s
                if s<bs: continue
                cap=maxell if overlap else min(maxell,dist)
                if cap<min_match: continue
                ell=2
                while ell<cap and tokens[i+ell]==tokens[s+ell]:
                    ell+=1
                if ell>best_ell:
                    best_ell=ell; best_dist=dist
                    if best_ell>=maxell and not tie_largest: break
            return (best_ell,best_dist)
        cs=(N if coder in ("lzma1","copy") else chunk_size)
        cs=max(1,cs)
        n_chunks=(N+cs-1)//cs if N else 0
        chunks=[]
        for ch in range(n_chunks):
            bs=ch*cs; be=min(N,bs+cs); positions=be-bs
            ring=[1,1,1,1]; toks=[]; i=bs
            while i<be:
                ell,dist=((0,0) if no_matches
                          else best_match(i,bs,be))
                take=ell>=min_match
                if take and lazy and i+1<be:
                    nell,_nd=best_match(i+1,bs,be)
                    if nell>=min_match and nell>=ell+1:
                        take=False
                if take:
                    if (not no_rep) and dist in ring:
                        slot=ring.index(dist); kind="rep"
                        charge=4+clog2(ell)
                        ring=[dist]+ring[:slot]+ring[slot+1:]
                    else:
                        slot=-1; kind="explicit"
                        charge=20+clog2(ell)
                        ring=[dist]+ring[:3]
                    toks.append(dict(kind=kind,start=i,chunk=ch,
                                     span=ell,ml=ell,of=dist,
                                     slot=slot,charge=charge))
                    i+=ell
                else:
                    toks.append(dict(kind="literal",start=i,
                                     chunk=ch,span=1,ml=0,of=0,
                                     slot=-1,charge=lit_charge,
                                     tok=tokens[i]))
                    i+=1
            tok_bits=sum(t["charge"] for t in toks)
            if coder=="copy":
                choice=1; hdr=0; payload_c=positions*Wlit
                pad=(-payload_c)%8; end_c=0
                lzma_total=None; unc_total=hdr+payload_c+pad
            elif coder=="lzma1":
                choice=0; hdr=0; payload_c=tok_bits+32
                pad=(-payload_c)%8; end_c=32
                lzma_total=hdr+payload_c+pad; unc_total=None
            else:
                lzma_payload=tok_bits+32
                lzma_pad=(-lzma_payload)%8
                lzma_total=48+lzma_payload+lzma_pad
                unc_payload=positions*Wlit
                unc_pad=(-unc_payload)%8
                unc_total=24+unc_payload+unc_pad
                if unc_total<lzma_total:
                    choice=1; hdr=24; payload_c=unc_payload
                    pad=unc_pad; end_c=0
                else:
                    choice=0; hdr=48; payload_c=lzma_payload
                    pad=lzma_pad; end_c=32
            chunks.append(dict(ch=ch,bs=bs,be=be,toks=toks,
                               choice=choice,hdr=hdr,
                               payload=payload_c,pad=pad,
                               end_c=end_c,tok_bits=tok_bits,
                               lzma_total=lzma_total,
                               unc_total=unc_total,
                               total=hdr+payload_c+pad))
        end_ctrl=(0 if coder in ("lzma1","copy")
                  else 8*n_chunks if nonsolid else 8)
        packed_bits=sum(c["total"] for c in chunks)+end_ctrl
        payload=sum(c["payload"] for c in chunks)
        chunk_hdr_total=sum(c["hdr"] for c in chunks)
        padding_total=sum(c["pad"] for c in chunks)
        # metadata
        if coder=="lzma1":
            coder_bytes=1+3+_u64_7z(5)+5; num_coders=1
        elif coder=="copy":
            coder_bytes=1+1; num_coders=1
        elif coder=="bcj":
            coder_bytes=(1+4+_u64_7z(0))+(1+1+_u64_7z(1)+1)
            num_coders=2
        else:
            coder_bytes=1+1+_u64_7z(1)+1; num_coders=1
        files=(max(1,(N+4095)//4096) if (solid or nonsolid)
               else 1)
        if nonsolid:
            packed_list=[(c["total"]+8)//8 for c in chunks] or [0]
            unpack_list=[c["be"]-c["bs"] for c in chunks] or [0]
            folders=len(packed_list)
        else:
            packed_list=[packed_bits//8]; unpack_list=[N]
            folders=1
        pack_bytes=(1+_u64_7z(0)+_u64_7z(len(packed_list))+1
                    +sum(_u64_7z(x) for x in packed_list)
                    +1+1+4*len(packed_list)+1)
        unpack_bytes=(1+1+_u64_7z(folders)+1
                      +folders*(_u64_7z(num_coders)+coder_bytes)
                      +1+sum(_u64_7z(x) for x in unpack_list)
                      +1+1+4*folders+1)
        if name_mode=="excluded":
            name_prop=0
        elif name_mode=="short":
            name_prop=1+_u64_7z(5)+1+4
        elif solid or nonsolid:
            name_prop=1+_u64_7z(1+24*files)+1+24*files
        else:
            name_prop=1+_u64_7z(25)+1+24
        ts_bytes=29 if timestamps else 0
        files_bytes=1+_u64_7z(files)+name_prop+ts_bytes+1
        metadata_bytes=4+pack_bytes+unpack_bytes+files_bytes
        sig_bits=0 if signature_excluded else 256
        if encoded_header:
            packed_hdr_bytes=metadata_bytes+4
            pack2=11+_u64_7z(packed_hdr_bytes)
            unpack2=17+_u64_7z(metadata_bytes)
            enc_bytes=2+pack2+unpack2+1+packed_hdr_bytes
            metadata_bits=8*enc_bytes
            container_bytes=[32,pack2,unpack2,packed_hdr_bytes,
                             3,enc_bytes]
            lit_payload_total=metadata_bits
        else:
            metadata_bits=8*metadata_bytes
            container_bytes=[32,pack_bytes,unpack_bytes,
                             files_bytes,4,metadata_bytes]
            lit_payload_total=metadata_bits
        if metadata_excluded:
            metadata_bits=0; lit_payload_total=0
        control_total=sig_bits
        short_total=chunk_hdr_total+padding_total+end_ctrl
        B=sig_bits+packed_bits+metadata_bits
        if container_excluded:
            B=packed_bits; control_total=0
            lit_payload_total=0
        header=B-payload
        elems=[]; elems_out=[]
        lit_counts=collections.Counter(); lit_lens={}
        attr={}; tok_contains={}; match_cov={}
        mlens=[]; odists=[]; rep_slots=[]
        n_lit=0; n_rep=0; n_explicit=0; cov_lit=0
        lit_bits=0; rep_bits=0; explicit_bits=0; end_bits=0
        dec_ok=True; covered=0
        n_elem=sum(1 if c["choice"] else len(c["toks"])
                   for c in chunks)
        hdr_share=(header/n_elem if n_elem else 0.0)
        fixed=header-chunk_hdr_total
        cum=0.0; chunk_profile=[]; block_starts=[]
        block_headers=[]; block_sizes=[]
        for c in chunks:
            bs,be=c["bs"],c["be"]; positions=be-bs
            block_starts.append(bs); block_sizes.append(positions)
            block_headers.append(c["hdr"]+(fixed if c["ch"]==0
                                           else 0))
            ctoks=c["toks"]
            c_lit=sum(1 for t in ctoks if t["kind"]=="literal")
            c_rep=sum(1 for t in ctoks if t["kind"]=="rep")
            c_exp=sum(1 for t in ctoks if t["kind"]=="explicit")
            c_covlit=(positions if c["choice"] else c_lit)
            c_covmatch=(0 if c["choice"]
                        else sum(t["ml"] for t in ctoks
                                 if t["kind"]!="literal"))
            if c["lzma_total"] is not None and c["unc_total"] is not None:
                savings_unc=c["unc_total"]-c["total"]
            else:
                savings_unc=0
            chunk_profile.append(
                [c["ch"],bs+1,be,
                 1 if c["choice"] else len(ctoks),positions,
                 c["choice"],1 if c["choice"] else 224,
                 c["hdr"],c["payload"],savings_unc,
                 c_lit,c_rep,c_exp,c_covlit,c_covmatch])
            if collect:
                if c["choice"]:
                    rec=list(tokens[bs:be])
                else:
                    rec=[]
                    for t in ctoks:
                        if t["kind"]=="literal":
                            rec.append(t["tok"])
                        else:
                            for k in range(t["ml"]):
                                rec.append(rec[len(rec)-t["of"]])
                dec_ok=bool(dec_ok and rec==tokens[bs:be])
                covered+=positions
            end_bits+=c["end_c"]
            pos_extra=((c["hdr"]+c["pad"]+c["end_c"])/positions
                       if positions else 0.0) \
                +(fixed/N if N else 0.0)
            if c["choice"]:
                charge=c["payload"]
                e_out=dict(kind="literal",start=bs,chunk=c["ch"],
                           pos=0,lb=-1,span=positions,match=None,
                           slot=-1,lh=-1,ls=-1,extra=0,
                           repeat=False,sym_kind="uncompressed",
                           literals=[(bs+k,tokens[bs+k])
                                     for k in range(positions)])
                e_out["charge"]=charge; e_out["mask_share"]=0.0
                e_out["header_share"]=hdr_share; e_out["tag"]=0.0
                e_out["lit_charge"]=charge
                elems.append(e_out); cum+=charge+hdr_share
                n_lit+=1; cov_lit+=positions; lit_bits+=charge
                if collect:
                    elems_out.append(
                        [len(elems),c["ch"],"uncompressed",bs+1,
                         positions,positions,charge,
                         r(charge+hdr_share),r(cum)])
                    for k in range(positions):
                        a=tokens[bs+k]
                        attr[a]=attr.get(a,0.0)+Wlit+pos_extra
                        lit_counts[a]+=1; lit_lens[a]=Wlit
                    for a in set(tokens[bs:be]):
                        tok_contains[a]=tok_contains.get(a,0)+1
                continue
            for t in ctoks:
                kind=t["kind"]; charge=t["charge"]
                if kind=="literal":
                    n_lit+=1; cov_lit+=1; lit_bits+=charge
                    lit_counts[t["tok"]]+=1
                    lit_lens[t["tok"]]=charge
                    e_out=dict(kind="literal",start=t["start"],
                               chunk=c["ch"],pos=t["start"]-bs,
                               lb=-1,span=1,match=None,slot=-1,
                               lh=-1,ls=-1,extra=0,repeat=False,
                               sym_kind="literal",
                               literals=[(t["start"],t["tok"])])
                    detail=t["tok"]
                else:
                    mlens.append(t["ml"]); odists.append(t["of"])
                    if kind=="rep":
                        n_rep+=1; rep_bits+=charge
                        rep_slots.append(t["slot"])
                    else:
                        n_explicit+=1; explicit_bits+=charge
                    e_out=dict(kind="match",start=t["start"],
                               chunk=c["ch"],pos=t["start"]-bs,
                               lb=t["slot"],span=t["ml"],
                               match=(t["ml"],t["of"]),
                               slot=t["slot"],lh=t["ml"],
                               ls=t["of"],extra=0,
                               repeat=(kind=="rep"),
                               sym_kind=kind,literals=[])
                    detail=[t["ml"],t["of"],t["slot"]]
                e_out["charge"]=charge; e_out["mask_share"]=0.0
                e_out["header_share"]=hdr_share; e_out["tag"]=0.0
                e_out["lit_charge"]=(charge if kind=="literal"
                                     else 0)
                elems.append(e_out); cum+=charge+hdr_share
                if collect:
                    elems_out.append(
                        [len(elems),c["ch"],kind,t["start"]+1,
                         t["span"],detail,charge,
                         r(charge+hdr_share),r(cum)])
                    cov=tokens[t["start"]:t["start"]+t["span"]]
                    per=charge/t["span"] if t["span"] else 0.0
                    for a in cov:
                        attr[a]=attr.get(a,0.0)+per+pos_extra
                    for a in set(cov):
                        tok_contains[a]=tok_contains.get(a,0)+1
                    if kind!="literal":
                        for a in cov:
                            match_cov[a]=match_cov.get(a,0)+1
        if collect:
            dec_ok=bool(dec_ok and covered==N)
        n_match=n_rep+n_explicit
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=lit_payload_total,
                    short_total=short_total,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=lit_bits,
                    match_main_total=rep_bits+explicit_bits,
                    n_short=n_rep,n_long=n_explicit,
                    n_blocks=n_chunks,block_size=cs,
                    block_sizes=block_sizes,
                    block_starts=block_starts,
                    block_headers=block_headers,
                    n_chunks=n_chunks,chunk_profile=chunk_profile,
                    lb_dist=_dist(rep_slots,len(rep_slots)),
                    lh_dist=_dist(mlens,len(mlens)),
                    ls_dist=_dist(odists,len(odists)),
                    extra_dist=_dist([c["pad"] for c in chunks],
                                     n_chunks),
                    main_len_dist=_dist(
                        [e["charge"] for e in elems],n_elem),
                    len_len_dist=_dist(
                        [c["hdr"] for c in chunks],n_chunks),
                    distinct_main=len(set(odists)),
                    distinct_len=len(set(mlens)),
                    header_per_chunk=(block_headers[0]
                                      if block_headers else 0),
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=n_elem,n_lit_elem=n_lit,
                    n_lit=n_lit,n_match=n_match,
                    alpha=sorted(fr),lit_lens=lit_lens,
                    mlens=mlens,odists=odists,
                    rep_slots=rep_slots,cov_lit=cov_lit,
                    n_unc_chunks=sum(c["choice"] for c in chunks),
                    n_lzma_chunks=sum(1-c["choice"]
                                      for c in chunks),
                    eob_bits=end_bits,
                    padding=padding_total,
                    container_bytes=container_bytes,
                    metadata_bytes=metadata_bytes,
                    packed_bits=packed_bits,
                    overhead=header)
    def _tar_header(name,data_bytes,gnu=False,typeflag=b"0",
                    prefix=b""):
        # one 512-byte USTAR (or labelled GNU) header block
        h=bytearray(512)
        def put(off,val):
            h[off:off+len(val)]=val
        put(0,name[:100])
        put(100,b"0000644\0"); put(108,b"0000000\0")
        put(116,b"0000000\0")
        put(124,("%011o\0"%data_bytes).encode())
        put(136,b"00000000000\0")
        put(148,b"        ")
        put(156,typeflag)
        if gnu:
            put(257,b"ustar "); put(263,b" \0")
        else:
            put(257,b"ustar\0"); put(263,b"00")
        put(265,b""); put(297,b"")
        put(329,b"0000000\0"); put(337,b"0000000\0")
        put(345,prefix[:155])
        chksum=sum(h)
        put(148,("%06o\0 "%chksum).encode())
        return bytes(h),chksum
    def _tar_encode(tokens,blocking=20,record_padding=True,
                    end_blocks=2,gnu=False,pax=False,
                    longname=False,name_mode="primary",
                    multi4096=False,container_excluded=False,
                    header_excluded=False,
                    end_record_excluded=False,
                    data_mode="packed",no_matches=False,
                    collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        # entry data payload (labelled by data_mode)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
        elif data_mode=="utf8":
            data_bytes=sum(len(t.encode())+1 for t in tokens)
            data_bits=8*data_bytes; dict_bytes=0
        elif data_mode=="dict":
            dict_bytes=sum(len(a.encode())+1 for a in alpha)
            data_bytes=dict_bytes+(N*Wlit+7)//8
            data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0
        byte_pad_bits=data_bytes*8-data_bits
        name=(b"x" if name_mode=="short"
              else b"a"*101 if longname
              else b"identifiers")
        prefix=(b"prefixdir" if name_mode=="prefix" else b"")
        hdr,chksum=_tar_header(name,data_bytes,gnu=gnu,
                               prefix=prefix)
        field_split=[100,8,8,8,12,12,8,1,100,6,2,32,32,8,8,155,12]
        extra_entries=0; extra_bytes=0
        if pax:
            rec=b"path=identifiers\n"
            rec=(str(len(rec)+4)+" "+rec.decode()).encode()
            _ph,_pc=_tar_header(b"PaxHeaders/identifiers",
                                len(rec),gnu=gnu,typeflag=b"x")
            extra_entries+=1; extra_bytes+=1024
        if longname:
            _lh,_lc=_tar_header(b"././@LongLink",102,
                                gnu=True,typeflag=b"L")
            extra_entries+=1; extra_bytes+=1024
        if multi4096 and data_mode=="packed":
            entries=[]
            for bs in range(0,N,4096) if N else [0]:
                cnt=min(4096,N-bs) if N else 0
                db=(cnt*Wlit+7)//8
                blk=((db+511)//512)*512 if db else 0
                entries.append((bs,cnt,db,blk))
            n_entries=len(entries)
            data_block_bytes=sum(e[3] for e in entries)
            header_bytes=512*n_entries
        else:
            entries=[(0,N,data_bytes,
                      ((data_bytes+511)//512)*512
                      if data_bytes else 0)]
            n_entries=1
            data_block_bytes=entries[0][3]
            header_bytes=512
        block_pad_bytes=data_block_bytes-data_bytes
        end_bytes=512*end_blocks
        subtotal=(extra_bytes+header_bytes+data_block_bytes
                  +end_bytes)
        record_size=512*blocking
        record_pad=0
        if record_padding and record_size>0:
            record_pad=(-subtotal)%record_size
        total_bytes=subtotal+record_pad
        B=8*total_bytes
        payload=data_bits
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        elif header_excluded:
            B=8*(total_bytes-header_bytes-extra_bytes)
            total_bytes=total_bytes-header_bytes-extra_bytes
        elif end_record_excluded:
            B=8*(extra_bytes+header_bytes+data_block_bytes)
            total_bytes=extra_bytes+header_bytes+data_block_bytes
        header=B-payload
        control_total=8*(header_bytes+extra_bytes)
        lit_payload_total=8*(end_bytes+record_pad)
        short_total=byte_pad_bits+8*block_pad_bytes
        container_bytes=[512,data_bytes,data_block_bytes,
                         end_bytes,record_pad,total_bytes,
                         chksum,field_split,dict_bytes,
                         n_entries+extra_entries]
        # symbol elements / decode (packed primary semantics)
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        dec_ok=True; covered=N
        if collect:
            # pack MSB-first and unpack, verify round-trip
            acc=0; nbits=0; packed=bytearray()
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec==tokens and len(packed)==
                        (N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[e[0]//4096 if multi4096 else 0,
                        e[0]+1,e[0]+e[1],e[1],e[1],0,chksum,
                        512,e[2],record_pad,e[1],0,0,e[1],0]
                       for e in entries]
        block_sizes=[e[1] for e in entries]
        block_starts=[e[0] for e in entries]
        block_headers=[4096]*len(entries)
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=lit_payload_total,
                    short_total=short_total,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=n_entries,block_size=4096,
                    block_sizes=block_sizes,
                    block_starts=block_starts,
                    block_headers=block_headers,
                    n_chunks=n_entries,
                    chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([short_total],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([512],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=4096,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=8*end_bytes,
                    padding=short_total+8*record_pad,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_block_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=block_pad_bytes,
                    end_bytes=end_bytes,record_pad=record_pad,
                    total_bytes=total_bytes,chksum=chksum)
    def _cpio_header(name,filesize,ino=1,mode=0o100644,
                     nlink=1,crc=False,check=0):
        fields=[ino,mode,0,0,nlink,0,filesize,0,0,0,0,
                len(name)+1,check]
        magic=b"070702" if crc else b"070701"
        hdr=magic+b"".join(("%08x"%f).encode() for f in fields)
        assert len(hdr)==110
        return hdr,fields,[("%08x"%f) for f in fields]
    def _cpio_encode(tokens,crc=False,fmt="newc",
                     trailer=True,archive_pad_to=512,
                     name_mode="primary",dir_entry=False,
                     symlink=False,hardlink=False,
                     multi4096=False,
                     container_excluded=False,
                     header_excluded=False,
                     trailer_padding_excluded=False,
                     data_mode="packed",no_matches=False,
                     collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        # packed data bytes (for CRC check / decode)
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
        elif data_mode=="utf8":
            data_bytes=sum(len(t.encode())+1 for t in tokens)
            data_bits=8*data_bytes; dict_bytes=0
        elif data_mode=="dict":
            dict_bytes=sum(len(a.encode())+1 for a in alpha)
            data_bytes=dict_bytes+(N*Wlit+7)//8
            data_bits=8*data_bytes
        elif symlink:
            target=b"identifiers-target"
            data_bytes=len(target); data_bits=8*data_bytes
            dict_bytes=0
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0
        byte_pad_bits=data_bytes*8-data_bits
        check=(sum(packed)%(1<<32)) if crc else 0
        name=(b"x" if name_mode=="short"
              else b"a"*101 if name_mode=="long101"
              else b"identifiers")
        mode=0o120777 if symlink else 0o100644
        hdr,fields,hexfields=_cpio_header(
            name,data_bytes,mode=mode,crc=crc,check=check)
        field_split=[6]+[8]*13+[len(name)+1]
        def entry_bytes(nm,db,align):
            hn=110+len(nm)+1
            pad=(-hn)%align if align else 0
            dpad=(-db)%align if align else 0
            return hn+pad,pad,dpad
        extra_bytes=0; extra_entries=0
        if dir_entry:
            e,_,_=entry_bytes(b"d",0,4)
            extra_bytes+=e; extra_entries+=1
        if hardlink:
            e,_,_=entry_bytes(name,0,4)
            extra_bytes+=e; extra_entries+=1
        if fmt=="odc":
            # 76-byte octal header, name unaligned, no data pad
            entry_hdr=76+len(name)+1; name_pad=0; data_pad=0
            trailer_bytes=(76+11) if trailer else 0
            entries=[(0,N,data_bytes,data_bytes)]
            n_entries=1; header_bytes=entry_hdr
            data_block_bytes=data_bytes
        elif fmt=="binary":
            entry_hdr=26+len(name)+1
            name_pad=(-entry_hdr)%2; entry_hdr+=name_pad
            data_pad=(-data_bytes)%2
            trailer_bytes=(26+11+((-37)%2)) if trailer else 0
            entries=[(0,N,data_bytes,data_bytes+data_pad)]
            n_entries=1; header_bytes=entry_hdr
            data_block_bytes=data_bytes+data_pad
        elif multi4096 and data_mode=="packed":
            entries=[]; header_bytes=0; data_block_bytes=0
            name_pad=(-(110+len(name)+1))%4
            for bs in range(0,N,4096) if N else [0]:
                cnt=min(4096,N-bs) if N else 0
                db=(cnt*Wlit+7)//8; dp=(-db)%4
                entries.append((bs,cnt,db,db+dp))
                header_bytes+=110+len(name)+1+name_pad
                data_block_bytes+=db+dp
            n_entries=len(entries); data_pad=data_block_bytes-sum(
                e[2] for e in entries)
            trailer_bytes=124 if trailer else 0
        else:
            entry_hdr,name_pad,data_pad=entry_bytes(
                name,data_bytes,4)
            trailer_bytes=124 if trailer else 0
            entries=[(0,N,data_bytes,data_bytes+data_pad)]
            n_entries=1; header_bytes=entry_hdr
            data_block_bytes=data_bytes+data_pad
        subtotal=(extra_bytes+header_bytes+data_block_bytes
                  +trailer_bytes)
        archive_pad=((-subtotal)%archive_pad_to
                     if archive_pad_to else 0)
        total_bytes=subtotal+archive_pad
        B=8*total_bytes; payload=data_bits
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        elif header_excluded:
            B=8*(total_bytes-header_bytes-extra_bytes)
            total_bytes=total_bytes-header_bytes-extra_bytes
        elif trailer_padding_excluded:
            keep=extra_bytes+header_bytes+data_bytes
            B=8*keep; total_bytes=keep
        header=B-payload
        control_total=8*(header_bytes+extra_bytes)
        lit_payload_total=8*(trailer_bytes+archive_pad)
        short_total=byte_pad_bits+8*data_pad
        container_bytes=[header_bytes,data_bytes,
                         data_block_bytes,trailer_bytes,
                         archive_pad,total_bytes,check,
                         field_split,dict_bytes,
                         n_entries+extra_entries,
                         fields,hexfields,name_pad,data_pad]
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        dec_ok=True; covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec==tokens and len(packed)==
                        (N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[e[0]//4096 if multi4096 else 0,
                        e[0]+1,e[0]+e[1],e[1],e[1],0,check,
                        header_bytes//max(1,n_entries),e[2],
                        archive_pad,e[1],0,0,e[1],0]
                       for e in entries]
        block_sizes=[e[1] for e in entries]
        block_starts=[e[0] for e in entries]
        block_headers=[4096]*len(entries)
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=lit_payload_total,
                    short_total=short_total,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=n_entries,block_size=4096,
                    block_sizes=block_sizes,
                    block_starts=block_starts,
                    block_headers=block_headers,
                    n_chunks=n_entries,
                    chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([short_total],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([header_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=4096,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=8*trailer_bytes,
                    padding=short_total+8*archive_pad,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_block_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=data_pad,
                    end_bytes=trailer_bytes,
                    record_pad=archive_pad,
                    total_bytes=total_bytes,chksum=check)
    def _ar_header(name_field,mtime,uid,gid,mode,size):
        def fld(val,width):
            s=str(val); assert len(s)<=width
            return s.ljust(width)
        render=[fld(name_field,16),fld(mtime,12),fld(uid,6),
                fld(gid,6),fld(mode,8),fld(size,10),"`\n"]
        hdr="".join(render).encode()
        assert len(hdr)==60
        fields=[name_field,mtime,uid,gid,mode,size]
        return hdr,fields,render
    def _ar_encode(tokens,fmt="primary",multi4096=False,
                   container_excluded=False,
                   global_excluded=False,
                   header_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
        elif data_mode=="utf8":
            data_bytes=sum(len(t.encode())+1 for t in tokens)
            data_bits=8*data_bytes; dict_bytes=0
        elif data_mode=="dict":
            dict_bytes=sum(len(a.encode())+1 for a in alpha)
            data_bytes=dict_bytes+(N*Wlit+7)//8
            data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0
        byte_pad_bits=data_bytes*8-data_bits
        name_field="identifiers/"; mtime=uid=gid=0
        mode="100644"; size=data_bytes; magic=b"!<arch>\n"
        extra_bytes=0; extra_entries=0; stored=data_bytes
        if fmt=="bsd":
            name_field="#1/11"; stored=data_bytes+11
        elif fmt=="gnu":
            name_field="/0"
            tbl=13; extra_bytes=60+tbl+(tbl%2); extra_entries=1
        elif fmt=="thin":
            magic=b"!<thin>\n"; stored=0
        elif fmt=="symtab":
            extra_bytes=60+4; extra_entries=1
        elif fmt=="nonzero":
            mtime=1700000000; uid=1000; gid=1000
        elif fmt=="short":
            name_field="x/"
        elif fmt=="long101":
            name_field="/0"
            tbl=102; extra_bytes=60+tbl+(tbl%2); extra_entries=1
        elif fmt=="noslash":
            name_field="identifiers"
        hdr,fields,render=_ar_header(name_field,mtime,uid,gid,
                                     mode,size)
        field_split=[8,16,12,6,6,8,10,2]
        if multi4096 and data_mode=="packed":
            entries=[]; header_bytes=8; data_block_bytes=0
            for bs in range(0,N,4096) if N else [0]:
                cnt=min(4096,N-bs) if N else 0
                db=(cnt*Wlit+7)//8; dp=db%2
                entries.append((bs,cnt,db,db+dp))
                header_bytes+=60; data_block_bytes+=db+dp
            n_entries=len(entries)
            data_pad=data_block_bytes-sum(e[2] for e in entries)
        else:
            data_pad=stored%2
            entries=[(0,N,data_bytes,stored+data_pad)]
            n_entries=1; header_bytes=8+60
            data_block_bytes=stored+data_pad
        total_bytes=(extra_bytes+header_bytes
                     +(data_block_bytes if not multi4096
                       else data_block_bytes))
        if multi4096:
            total_bytes=extra_bytes+header_bytes+data_block_bytes
        B=8*total_bytes; payload=data_bits
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        elif global_excluded:
            B=8*(total_bytes-8); total_bytes=total_bytes-8
        elif header_excluded:
            B=8*(total_bytes-60); total_bytes=total_bytes-60
        header=B-payload
        control_total=8*68
        lit_payload_total=0
        short_total=byte_pad_bits+8*data_pad
        container_bytes=[68,data_bytes,stored+data_pad,0,0,
                         total_bytes,0,field_split,dict_bytes,
                         n_entries+extra_entries,fields,render,
                         0,data_pad]
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        dec_ok=True; covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec==tokens and len(packed)==
                        (N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[e[0]//4096 if multi4096 else 0,
                        e[0]+1,e[0]+e[1],e[1],e[1],0,0,
                        68,e[2],0,e[1],0,0,e[1],0]
                       for e in entries]
        block_sizes=[e[1] for e in entries]
        block_starts=[e[0] for e in entries]
        block_headers=[4096]*len(entries)
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=lit_payload_total,
                    short_total=short_total,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=n_entries,block_size=4096,
                    block_sizes=block_sizes,
                    block_starts=block_starts,
                    block_headers=block_headers,
                    n_chunks=n_entries,
                    chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([short_total],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([68],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=4096,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,
                    padding=short_total,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_block_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=data_pad,
                    end_bytes=0,record_pad=0,
                    total_bytes=total_bytes,chksum=0)
    def _rar_vint(v):
        out=bytearray()
        while True:
            b=v&127; v>>=7
            if v: out.append(b|128)
            else: out.append(b); break
        return bytes(out)
    def _rar_crc32(data):
        crc=4294967295
        for byte in data:
            crc^=byte
            for _ in range(8):
                crc=(crc>>1)^(3988292384 if crc&1 else 0)
        return crc^4294967295
    def _rar_block(fields_after_size,extra=b""):
        # fields_after_size: list of ints (vints); extra raw bytes
        # (name) appended after vints, counted in header_size.
        body=b"".join(_rar_vint(v) for v in fields_after_size)+extra
        header_size=len(body)
        rest=_rar_vint(header_size)+body
        crc=_rar_crc32(rest)
        block=crc.to_bytes(4,"little")+rest
        return block,crc,header_size
    def _rar_encode(tokens,fmt="primary",multi4096=False,
                   split4096=False,
                   container_excluded=False,
                   signature_excluded=False,
                   headers_excluded=False,
                   end_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
        elif data_mode=="utf8":
            data_bytes=sum(len(t.encode())+1 for t in tokens)
            data_bits=8*data_bytes; dict_bytes=0
        elif data_mode=="dict":
            dict_bytes=sum(len(a.encode())+1 for a in alpha)
            data_bytes=dict_bytes+(N*Wlit+7)//8
            data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0
        byte_pad_bits=data_bytes*8-data_bits
        name="identifiers"; archive_flags=0
        signature=bytes([82,97,114,33,26,7,1,0])
        main_block_bytes=8; extra_bytes=0; extra_blocks=0
        stored=data_bytes; payload=data_bits
        if fmt=="rar4":
            signature=bytes([82,97,114,33,26,7,0])
            main_block_bytes=13
        elif fmt=="solid":
            archive_flags=1
        elif fmt=="recovery":
            extra_bytes=24; extra_blocks=1
        elif fmt=="encryption":
            extra_bytes=32; extra_blocks=1
        elif fmt=="comment":
            extra_bytes=16; extra_blocks=1
        elif fmt=="short":
            name="x"
        elif fmt=="long101":
            name="i"*101
        elif fmt=="directory":
            name="identifiers/"; stored=0; payload=0
        name_bytes=name.encode()
        # main header: type1 flags0 archive_flags
        if fmt=="rar4":
            main_crc=0; main_hsize=13; main_fields=[1,0,archive_flags]
            main_vintlens=[1,1,1]
        else:
            main_blk,main_crc,main_hsize=_rar_block(
                [1,0,archive_flags])
            assert len(main_blk)==8 and main_hsize==3
            main_fields=[1,0,archive_flags]
            main_vintlens=[len(_rar_vint(v)) for v in
                           [main_hsize]+main_fields]
        def file_block(db):
            fields=[2,2,db,0,db,32,0,2,len(name_bytes)]
            blk,crc,hsize=_rar_block(fields,name_bytes)
            vl=[len(_rar_vint(v)) for v in [hsize]+fields]
            return blk,crc,hsize,fields,vl
        fblk,file_crc,file_hsize,file_fields,file_vintlens=\
            file_block(stored)
        end_blk,end_crc,end_hsize=_rar_block([5,0,0])
        assert len(end_blk)==8 and end_hsize==3
        end_fields=[5,0,0]
        end_vintlens=[len(_rar_vint(v)) for v in
                      [end_hsize]+end_fields]
        field_split=[len(signature),main_block_bytes,
                     len(fblk),8]
        if split4096 and data_mode=="packed":
            entries=[]; total_bytes=0
            for bs in range(0,N,4096) if N else [0]:
                cnt=min(4096,N-bs) if N else 0
                db=(cnt*Wlit+7)//8
                fb,_,_,_,_=file_block(db)
                vol=len(signature)+main_block_bytes+len(fb)+db+8
                entries.append((bs,cnt,db,vol))
                total_bytes+=vol
            n_entries=len(entries)
            header_bytes=total_bytes-sum(e[2] for e in entries)
            data_block_bytes=sum(e[2] for e in entries)
        elif multi4096 and data_mode=="packed":
            entries=[]; total_bytes=len(signature)+\
                main_block_bytes+8
            for bs in range(0,N,4096) if N else [0]:
                cnt=min(4096,N-bs) if N else 0
                db=(cnt*Wlit+7)//8
                fb,_,_,_,_=file_block(db)
                entries.append((bs,cnt,db,len(fb)+db))
                total_bytes+=len(fb)+db
            n_entries=len(entries)
            header_bytes=total_bytes-sum(e[2] for e in entries)
            data_block_bytes=sum(e[2] for e in entries)
        else:
            entries=[(0,N,stored,stored)]
            n_entries=1
            header_bytes=(len(signature)+main_block_bytes
                          +len(fblk)+8+extra_bytes)
            data_block_bytes=stored
            total_bytes=header_bytes+data_block_bytes
        B=8*total_bytes
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        elif signature_excluded:
            B=8*(total_bytes-len(signature))
            total_bytes=total_bytes-len(signature)
        elif headers_excluded:
            hb=main_block_bytes+len(fblk)+8
            B=8*(total_bytes-hb); total_bytes=total_bytes-hb
        elif end_excluded:
            B=8*(total_bytes-8); total_bytes=total_bytes-8
        header=B-payload
        control_total=8*header_bytes
        lit_payload_total=0
        short_total=byte_pad_bits
        container_bytes=[field_split,data_bytes,stored,
                         total_bytes,main_crc,file_crc,end_crc,
                         main_hsize,file_hsize,end_hsize,
                         main_fields,file_fields,end_fields,
                         main_vintlens,file_vintlens,
                         end_vintlens,name,dict_bytes,
                         n_entries+extra_blocks,extra_bytes,
                         list(signature)]
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        dec_ok=True; covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec==tokens and len(packed)==
                        (N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[e[0]//4096 if (multi4096 or split4096)
                        else 0,
                        e[0]+1,e[0]+e[1],e[1],e[1],0,0,
                        header_bytes,e[2],0,e[1],0,0,e[1],0]
                       for e in entries]
        block_sizes=[e[1] for e in entries]
        block_starts=[e[0] for e in entries]
        block_headers=[header_bytes]*len(entries)
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=lit_payload_total,
                    short_total=short_total,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=n_entries,block_size=4096,
                    block_sizes=block_sizes,
                    block_starts=block_starts,
                    block_headers=block_headers,
                    n_chunks=n_entries,
                    chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([short_total],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([header_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=header_bytes,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,
                    padding=short_total,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_block_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=0,
                    end_bytes=8,record_pad=0,
                    total_bytes=total_bytes,chksum=file_crc)
    def _cab_encode(tokens,fmt="primary",multi_file4096=False,
                   multi_folder4096=False,block_size=32768,
                   container_excluded=False,
                   cfheader_excluded=False,
                   cffolder_excluded=False,
                   cffile_excluded=False,
                   cfdata_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
        elif data_mode=="utf8":
            data_bytes=sum(len(t.encode())+1 for t in tokens)
            data_bits=8*data_bytes; dict_bytes=0
        elif data_mode=="dict":
            dict_bytes=sum(len(a.encode())+1 for a in alpha)
            data_bytes=dict_bytes+(N*Wlit+7)//8
            data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0
        byte_pad_bits=data_bytes*8-data_bits
        name="identifiers"; flags=0; set_id=0; i_cabinet=0
        type_compress=0; extra_bytes=0
        stored=data_bytes; payload=data_bits
        if fmt=="mszip":
            type_compress=1
        elif fmt=="lzx":
            type_compress=0x1503
        elif fmt=="quantum":
            type_compress=0x0201
        elif fmt=="reserved":
            flags=0x0004; extra_bytes=12
        elif fmt=="prevnext":
            flags=0x0001|0x0002; extra_bytes=24
        elif fmt=="setid":
            set_id=1; i_cabinet=1
        elif fmt=="short":
            name="x"
        elif fmt=="long101":
            name="i"*101
        elif fmt=="directory":
            name="identifiers/"; stored=0; payload=0
        name_bytes=name.encode()
        # entries: token-count chunks
        if (multi_file4096 or multi_folder4096) \
                and data_mode=="packed":
            counts=[min(4096,N-bs) for bs in range(0,N,4096)] \
                if N else [0]
        else:
            counts=[N]
        n_entries=len(counts)
        n_folders=n_entries if multi_folder4096 else 1
        entry_data=[]
        for cnt in counts:
            if fmt=="directory":
                db=0
            elif data_mode=="packed" and n_entries>1:
                db=(cnt*Wlit+7)//8
            else:
                db=stored
            entry_data.append(db)
        data_block_bytes=sum(entry_data)
        # CFDATA blocks per entry
        entry_blocks=[]; chunk_bytes=[]
        for db in entry_data:
            nb=max(1,(db+block_size-1)//block_size)
            entry_blocks.append(nb)
            rem=db
            for _ in range(nb):
                c=min(block_size,rem) if rem else 0
                chunk_bytes.append(c); rem-=c
        nblocks=sum(entry_blocks)
        cffile_each=16+len(name_bytes)+1
        cfheader_bytes=36; cffolder_bytes=8*n_folders
        cffile_bytes=cffile_each*n_entries
        cfdata_bytes=8*nblocks
        coff_files=cfheader_bytes+extra_bytes+cffolder_bytes
        coff_cab_start=coff_files+cffile_bytes
        # per-folder coffCabStart: data of folder i follows all
        # headers/files then prior folders' CFDATA+data
        folder_starts=[]; _off=coff_cab_start
        if multi_folder4096:
            for i in range(n_entries):
                folder_starts.append(_off)
                _off+=8*entry_blocks[i]+entry_data[i]
        else:
            folder_starts=[coff_cab_start]
        total_bytes=(cfheader_bytes+extra_bytes+cffolder_bytes
                     +cffile_bytes+cfdata_bytes+data_block_bytes)
        cb_cabinet=total_bytes
        B=8*total_bytes
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        elif cfheader_excluded:
            B=8*(total_bytes-cfheader_bytes)
            total_bytes=total_bytes-cfheader_bytes
        elif cffolder_excluded:
            B=8*(total_bytes-cffolder_bytes)
            total_bytes=total_bytes-cffolder_bytes
        elif cffile_excluded:
            B=8*(total_bytes-cffile_bytes)
            total_bytes=total_bytes-cffile_bytes
        elif cfdata_excluded:
            B=8*(total_bytes-cfdata_bytes)
            total_bytes=total_bytes-cfdata_bytes
        header=B-payload
        header_bytes=total_bytes-data_block_bytes
        control_total=8*(cfheader_bytes+extra_bytes
                         +cffolder_bytes+cffile_bytes+cfdata_bytes)
        lit_payload_total=0
        short_total=byte_pad_bits
        field_split=[cfheader_bytes+extra_bytes,cffolder_bytes,
                     cffile_bytes,cfdata_bytes]
        container_bytes=[field_split,data_bytes,stored,
                         total_bytes,nblocks,coff_files,
                         folder_starts,cb_cabinet,flags,
                         set_id,i_cabinet,type_compress,
                         [3,1],n_folders,n_entries,
                         [0x0021,0,0x20],name,dict_bytes,
                         n_entries,extra_bytes,
                         list(b"MSCF"),chunk_bytes,block_size]
        entries=[]; _bs=0
        for cnt,db in zip(counts,entry_data):
            entries.append((_bs,cnt,db,db)); _bs+=cnt
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        dec_ok=True; covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec==tokens and len(packed)==
                        (N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[e[0]//4096 if n_entries>1 else 0,
                        e[0]+1,e[0]+e[1],e[1],e[1],0,0,
                        header_bytes,e[2],0,e[1],0,0,e[1],0]
                       for e in entries]
        block_sizes=[e[1] for e in entries]
        block_starts=[e[0] for e in entries]
        block_headers=[header_bytes]*len(entries)
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=lit_payload_total,
                    short_total=short_total,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=n_entries,block_size=block_size,
                    block_sizes=block_sizes,
                    block_starts=block_starts,
                    block_headers=block_headers,
                    n_chunks=n_entries,
                    chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([short_total],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([header_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=header_bytes,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,
                    padding=short_total,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_block_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=0,
                    end_bytes=cfdata_bytes,record_pad=0,
                    total_bytes=total_bytes,chksum=0)
    def _arj_crc32(data):
        crc=4294967295
        for byte in data:
            crc^=byte
            for _ in range(8):
                crc=(crc>>1)^(3988292384 if crc&1 else 0)
        return crc^4294967295
    def _arj_encode(tokens,fmt="primary",multi_file4096=False,
                   container_excluded=False,
                   main_excluded=False,
                   file_excluded=False,
                   end_excluded=False,
                   crc_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
            raw_data=bytes(index[t]&255 for t in tokens)
        elif data_mode=="utf8":
            raw_data=b"".join(t.encode()+b"\n" for t in tokens)
            data_bytes=len(raw_data); data_bits=8*data_bytes
            dict_bytes=0
        elif data_mode=="dict":
            dict_raw=b"".join(a.encode()+b"\n" for a in alpha)
            dict_bytes=len(dict_raw)
            raw_data=dict_raw+bytes(packed)
            data_bytes=len(raw_data); data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0; raw_data=bytes(packed)
        byte_pad_bits=data_bytes*8-data_bits
        archive_name="identifiers.arj"; name="identifiers"
        method=0; main_flags=0; file_flags=0
        archive_comment=b""; file_comment=b""
        extended_bytes=0; extra_bytes=0
        stored=data_bytes; payload=data_bits
        if fmt in ("method1","method2","method3","method4"):
            method=int(fmt[-1])
        elif fmt=="garble":
            file_flags=1
        elif fmt=="volume":
            main_flags=4
        elif fmt=="chapter":
            main_flags=8
        elif fmt=="extended16":
            extended_bytes=16; extra_bytes=16
        elif fmt=="archive_comment16":
            archive_comment=b"c"*16; extra_bytes=16
        elif fmt=="file_comment16":
            file_comment=b"c"*16; extra_bytes=16
        elif fmt=="short":
            name="x"
        elif fmt=="long101":
            name="i"*101
        elif fmt=="directory":
            name="identifiers/"; stored=0; payload=0
        if multi_file4096 and data_mode=="packed":
            counts=[min(4096,N-bs) for bs in range(0,N,4096)] \
                if N else [0]
        else:
            counts=[N]
        n_entries=len(counts)
        entry_data=[]
        for cnt in counts:
            if fmt=="directory":
                db=0
            elif data_mode=="packed" and n_entries>1:
                db=(cnt*Wlit+7)//8
            else:
                db=stored
            entry_data.append(db)
        data_block_bytes=sum(entry_data)
        main_block_bytes=(34+len(archive_name.encode())+1
                          +len(archive_comment)+1+4+2)
        file_block_each=(34+len(name.encode())+1
                         +len(file_comment)+1+4+2+extended_bytes)
        file_block_bytes=file_block_each*n_entries
        end_bytes=4
        total_bytes=(main_block_bytes+file_block_bytes
                     +data_block_bytes+end_bytes)
        # CRCs over basic header (30 bytes after ID+size) +
        # name+NUL+comment+NUL, little-endian fields, labelled.
        def _u16(v): return (v&65535).to_bytes(2,"little")
        def _u32(v): return (v&4294967295).to_bytes(4,"little")
        main_basic=(bytes([30,11,1,2,main_flags,0,2,0])
                    +_u32(0)+_u32(0)+_u32(total_bytes)
                    +_u32(0)+_u16(0)+_u16(0)+bytes([0,0]))
        assert len(main_basic)==30
        main_crc=_arj_crc32(main_basic
                            +archive_name.encode()+b"\x00"
                            +archive_comment+b"\x00")
        original_crc=_arj_crc32(raw_data[:stored])
        file_basic=(bytes([30,11,1,2,file_flags,method,0,0])
                    +_u32(0)+_u32(stored)+_u32(stored)
                    +_u32(original_crc)+_u16(0)+_u16(0x20)
                    +_u16(0))
        assert len(file_basic)==30
        file_crc=_arj_crc32(file_basic+name.encode()+b"\x00"
                            +file_comment+b"\x00")
        archive_size=total_bytes
        B=8*total_bytes
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        elif main_excluded:
            B=8*(total_bytes-main_block_bytes)
            total_bytes=total_bytes-main_block_bytes
        elif file_excluded:
            B=8*(total_bytes-file_block_bytes)
            total_bytes=total_bytes-file_block_bytes
        elif end_excluded:
            B=8*(total_bytes-end_bytes)
            total_bytes=total_bytes-end_bytes
        elif crc_excluded:
            B=8*(total_bytes-12); total_bytes=total_bytes-12
        header=B-payload
        header_bytes=total_bytes-data_block_bytes
        control_total=8*(main_block_bytes+file_block_bytes
                         +end_bytes)
        lit_payload_total=0
        short_total=byte_pad_bits
        field_split=[main_block_bytes,file_block_bytes,end_bytes]
        main_fields=[0xEA60,30,30,11,1,2,main_flags,0,2,0,
                     0,0,archive_size,0,0,0,0,0]
        file_fields=[0xEA60,30,30,11,1,2,file_flags,method,0,0,
                     0,stored,stored,original_crc,0,0x20,0]
        container_bytes=[field_split,data_bytes,stored,
                         total_bytes,n_entries,main_block_bytes,
                         [main_crc,file_crc,original_crc],
                         main_fields,file_fields,archive_name,
                         name,dict_bytes,n_entries,extra_bytes,
                         [0xEA,0x60],entry_data,extended_bytes,
                         len(archive_comment),
                         len(file_comment),method]
        entries=[]; _bs=0
        for cnt,db in zip(counts,entry_data):
            entries.append((_bs,cnt,db,db)); _bs+=cnt
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        dec_ok=True; covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec==tokens and len(packed)==
                        (N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[e[0]//4096 if n_entries>1 else 0,
                        e[0]+1,e[0]+e[1],e[1],e[1],0,0,
                        header_bytes,e[2],0,e[1],0,0,e[1],0]
                       for e in entries]
        block_sizes=[e[1] for e in entries]
        block_starts=[e[0] for e in entries]
        block_headers=[header_bytes]*len(entries)
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=lit_payload_total,
                    short_total=short_total,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=n_entries,block_size=4096,
                    block_sizes=block_sizes,
                    block_starts=block_starts,
                    block_headers=block_headers,
                    n_chunks=n_entries,
                    chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([short_total],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([header_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=header_bytes,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,
                    padding=short_total,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_block_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=0,
                    end_bytes=end_bytes,record_pad=0,
                    total_bytes=total_bytes,chksum=file_crc)
    def _lha_crc16(data):
        crc=0
        for byte in data:
            crc^=byte
            for _ in range(8):
                crc=(crc>>1)^(40961 if crc&1 else 0)
        return crc&65535
    def _lha_encode(tokens,fmt="primary",multi_file4096=False,
                   container_excluded=False,
                   header_excluded=False,
                   end_excluded=False,
                   crc_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
            raw_data=bytes(index[t]&255 for t in tokens)
        elif data_mode=="utf8":
            raw_data=b"".join(t.encode()+b"\n" for t in tokens)
            data_bytes=len(raw_data); data_bits=8*data_bytes
            dict_bytes=0
        elif data_mode=="dict":
            dict_raw=b"".join(a.encode()+b"\n" for a in alpha)
            dict_bytes=len(dict_raw)
            raw_data=dict_raw+bytes(packed)
            data_bytes=len(raw_data); data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0; raw_data=bytes(packed)
        byte_pad_bits=data_bytes*8-data_bits
        name="identifiers"; method="-lh0-"; level=1
        extra_bytes=0; extended_bytes=0; ext_size=0
        stored=data_bytes; payload=data_bits
        if fmt in ("lh1","lh5","lh6","lh7","lzs","lz5"):
            method="-"+fmt+"-"
        elif fmt=="level0":
            level=0
        elif fmt=="level2":
            level=2
        elif fmt in ("extended16","dir_extended","comment16"):
            extended_bytes=16; extra_bytes=16; ext_size=16
        elif fmt=="short":
            name="x"
        elif fmt=="long101":
            name="i"*101
        elif fmt=="directory":
            name="identifiers/"; stored=0; payload=0
        if multi_file4096 and data_mode=="packed":
            counts=[min(4096,N-bs) for bs in range(0,N,4096)] \
                if N else [0]
        else:
            counts=[N]
        n_entries=len(counts)
        entry_data=[]
        for cnt in counts:
            if fmt=="directory":
                db=0
            elif data_mode=="packed" and n_entries>1:
                db=(cnt*Wlit+7)//8
            else:
                db=stored
            entry_data.append(db)
        data_block_bytes=sum(entry_data)
        # Level-1 header after size+checksum: method 5 +
        # compressed u32 + original u32 + timestamp u32 +
        # attr u8 + level u8 + namelen u8 + name + CRC16 u16
        # + OS u8 + extended size u16 = 25+len(name) bytes.
        # Level 0 omits CRC/OS/extended (20+len(name) after
        # size+checksum). Level 2 replaces size+checksum u8s
        # with a u16 header size (labelled), same byte count.
        if level==0:
            after=20+len(name.encode())
        else:
            after=25+len(name.encode())
        header_size=after
        header_block_each=2+after+extended_bytes
        header_block_bytes=header_block_each*n_entries
        end_bytes=1
        total_bytes=header_block_bytes+data_block_bytes+end_bytes
        crc16=_lha_crc16(raw_data[:stored])
        def _u16(v): return (v&65535).to_bytes(2,"little")
        def _u32(v): return (v&4294967295).to_bytes(4,"little")
        after_bytes=(method.encode()+_u32(stored)+_u32(stored)
                     +_u32(0)+bytes([0x20,level,len(name.encode())])
                     +name.encode())
        if level!=0:
            after_bytes+=_u16(crc16)+bytes([0x55])+_u16(ext_size)
        assert len(after_bytes)==after
        checksum=sum(after_bytes)%256 if level!=2 else 0
        archive_size=total_bytes
        B=8*total_bytes
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        elif header_excluded:
            B=8*(total_bytes-header_block_bytes)
            total_bytes=total_bytes-header_block_bytes
        elif end_excluded:
            B=8*(total_bytes-end_bytes)
            total_bytes=total_bytes-end_bytes
        elif crc_excluded:
            B=8*(total_bytes-3); total_bytes=total_bytes-3
        header=B-payload
        header_bytes=total_bytes-data_block_bytes
        control_total=8*(header_block_bytes+end_bytes)
        lit_payload_total=0
        short_total=byte_pad_bits
        field_split=[header_block_bytes,end_bytes]
        header_fields=[header_size,checksum,method,stored,stored,
                       0,0x20,level,len(name.encode()),name,
                       crc16 if level!=0 else 0,
                       0x55 if level!=0 else 0,ext_size]
        container_bytes=[field_split,data_bytes,stored,
                         total_bytes,n_entries,header_block_bytes,
                         [checksum,crc16],header_fields,name,
                         method,dict_bytes,n_entries,extra_bytes,
                         entry_data,extended_bytes,level,
                         0x55 if level!=0 else 0]
        entries=[]; _bs=0
        for cnt,db in zip(counts,entry_data):
            entries.append((_bs,cnt,db,db)); _bs+=cnt
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        dec_ok=True; covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec==tokens and len(packed)==
                        (N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[e[0]//4096 if n_entries>1 else 0,
                        e[0]+1,e[0]+e[1],e[1],e[1],0,0,
                        header_bytes,e[2],0,e[1],0,0,e[1],0]
                       for e in entries]
        block_sizes=[e[1] for e in entries]
        block_starts=[e[0] for e in entries]
        block_headers=[header_bytes]*len(entries)
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=lit_payload_total,
                    short_total=short_total,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=n_entries,block_size=4096,
                    block_sizes=block_sizes,
                    block_starts=block_starts,
                    block_headers=block_headers,
                    n_chunks=n_entries,
                    chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([short_total],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([header_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=header_bytes,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,
                    padding=short_total,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_block_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=0,
                    end_bytes=end_bytes,record_pad=0,
                    total_bytes=total_bytes,chksum=crc16)
    def _arc_crc16(data):
        crc=0
        for byte in data:
            crc^=byte
            for _ in range(8):
                crc=(crc>>1)^(40961 if crc&1 else 0)
        return crc&65535
    def _arc_encode(tokens,fmt="primary",multi_file4096=False,
                   container_excluded=False,
                   header_excluded=False,
                   end_excluded=False,
                   crc_excluded=False,datetime_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
            raw_data=bytes(index[t]&255 for t in tokens)
        elif data_mode=="utf8":
            raw_data=b"".join(t.encode()+b"\n" for t in tokens)
            data_bytes=len(raw_data); data_bits=8*data_bytes
            dict_bytes=0
        elif data_mode=="dict":
            dict_raw=b"".join(a.encode()+b"\n" for a in alpha)
            dict_bytes=len(dict_raw)
            raw_data=dict_raw+bytes(packed)
            data_bytes=len(raw_data); data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0; raw_data=bytes(packed)
        byte_pad_bits=data_bytes*8-data_bits
        name="identifiers"; method=2
        extra_bytes=0; extended_bytes=0; ext_size=0
        stored=data_bytes; payload=data_bits
        if fmt.startswith("method"):
            method=int(fmt[6:])
        elif fmt=="short":
            name="x"
        elif fmt=="long13":
            name="identifiers12"
        elif fmt=="truncated101":
            name="i"*13
        elif fmt=="directory":
            name="identifiers/"; stored=0; payload=0
        if multi_file4096 and data_mode=="packed":
            counts=[min(4096,N-bs) for bs in range(0,N,4096)] \
                if N else [0]
        else:
            counts=[N]
        n_entries=len(counts)
        entry_data=[]
        for cnt in counts:
            if fmt=="directory":
                db=0
            elif data_mode=="packed" and n_entries>1:
                db=(cnt*Wlit+7)//8
            else:
                db=stored
            entry_data.append(db)
        data_block_bytes=sum(entry_data)
        # ARC entry header 29 bytes: marker u8 0x1A + method
        # u8 + filename field 13 bytes (name + NUL padding) +
        # compressed u32 LE + DOS date u16 0x0021 + DOS time
        # u16 0 + CRC-16 u16 LE + original u32 LE.
        header_size=29
        header_block_each=29
        header_block_bytes=header_block_each*n_entries
        end_bytes=2
        total_bytes=header_block_bytes+data_block_bytes+end_bytes
        crc16=_arc_crc16(raw_data[:stored])
        def _u16(v): return (v&65535).to_bytes(2,"little")
        def _u32(v): return (v&4294967295).to_bytes(4,"little")
        filename_field=name.encode()[:13].ljust(13,b"\x00")
        nul_padding=13-len(name.encode()[:13])
        header_block=(bytes([0x1A,method])+filename_field
                      +_u32(stored)+_u16(0x0021)+_u16(0)
                      +_u16(crc16)+_u32(stored))
        assert len(header_block)==29
        checksum=crc16
        archive_size=total_bytes
        B=8*total_bytes
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        elif header_excluded:
            B=8*(total_bytes-header_block_bytes)
            total_bytes=total_bytes-header_block_bytes
        elif end_excluded:
            B=8*(total_bytes-end_bytes)
            total_bytes=total_bytes-end_bytes
        elif crc_excluded:
            B=8*(total_bytes-2); total_bytes=total_bytes-2
        elif datetime_excluded:
            B=8*(total_bytes-4); total_bytes=total_bytes-4
        header=B-payload
        header_bytes=total_bytes-data_block_bytes
        control_total=8*(header_block_bytes+end_bytes)
        lit_payload_total=0
        short_total=byte_pad_bits
        field_split=[header_block_each,end_bytes]
        header_fields=[0x1A,method,name,nul_padding,stored,
                       0x0021,0,crc16,stored]
        container_bytes=[field_split,data_bytes,stored,
                         total_bytes,n_entries,header_block_each,
                         [crc16],header_fields,name,
                         method,dict_bytes,n_entries,extra_bytes,
                         entry_data,extended_bytes,method,
                         0x1A]
        entries=[]; _bs=0
        for cnt,db in zip(counts,entry_data):
            entries.append((_bs,cnt,db,db)); _bs+=cnt
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        dec_ok=True; covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec==tokens and len(packed)==
                        (N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[e[0]//4096 if n_entries>1 else 0,
                        e[0]+1,e[0]+e[1],e[1],e[1],0,0,
                        header_bytes,e[2],0,e[1],0,0,e[1],0]
                       for e in entries]
        block_sizes=[e[1] for e in entries]
        block_starts=[e[0] for e in entries]
        block_headers=[header_bytes]*len(entries)
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=lit_payload_total,
                    short_total=short_total,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=n_entries,block_size=4096,
                    block_sizes=block_sizes,
                    block_starts=block_starts,
                    block_headers=block_headers,
                    n_chunks=n_entries,
                    chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([short_total],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([header_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=header_bytes,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,
                    padding=short_total,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_block_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=0,
                    end_bytes=end_bytes,record_pad=0,
                    total_bytes=total_bytes,chksum=crc16)
    def _zoo_crc16(data):
        crc=0
        for byte in data:
            crc^=byte
            for _ in range(8):
                crc=(crc>>1)^(40961 if crc&1 else 0)
        return crc&65535
    def _zoo_encode(tokens,fmt="primary",multi_file4096=False,
                   container_excluded=False,
                   archive_excluded=False,
                   entry_excluded=False,
                   crc_excluded=False,datetime_excluded=False,
                   reserved_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
            raw_data=bytes(index[t]&255 for t in tokens)
        elif data_mode=="utf8":
            raw_data=b"".join(t.encode()+b"\n" for t in tokens)
            data_bytes=len(raw_data); data_bits=8*data_bytes
            dict_bytes=0
        elif data_mode=="dict":
            dict_raw=b"".join(a.encode()+b"\n" for a in alpha)
            dict_bytes=len(dict_raw)
            raw_data=dict_raw+bytes(packed)
            data_bytes=len(raw_data); data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0; raw_data=bytes(packed)
        byte_pad_bits=data_bytes*8-data_bits
        name="identifiers"; method=0
        extra_bytes=0; extended_bytes=0; ext_size=0
        archive_comment=0; entry_comment=0; var_dir=0
        deleted=0
        stored=data_bytes; payload=data_bits
        if fmt.startswith("method"):
            method=int(fmt[6:])
        elif fmt=="short":
            name="x"
        elif fmt=="long13":
            name="identifiers12"
        elif fmt=="truncated101":
            name="i"*13
        elif fmt=="archive-comment16":
            archive_comment=16; extra_bytes=16
        elif fmt=="entry-comment16":
            entry_comment=16; extra_bytes=16
        elif fmt=="var-dir8":
            var_dir=8; extended_bytes=8
        elif fmt=="deleted1":
            deleted=1
        if multi_file4096 and data_mode=="packed":
            counts=[min(4096,N-bs) for bs in range(0,N,4096)] \
                if N else [0]
        else:
            counts=[N]
        n_entries=len(counts)
        entry_data=[]
        for cnt in counts:
            if data_mode=="packed" and n_entries>1:
                db=(cnt*Wlit+7)//8
            else:
                db=stored
            entry_data.append(db)
        data_block_bytes=sum(entry_data)
        # ZOO archive header 34 bytes + entry header 56 bytes,
        # little-endian fields, tag 0xFDC4A7DC, stored method 0.
        import binascii as _binascii
        crc16=_zoo_crc16(raw_data[:stored])
        crc32=_binascii.crc32(raw_data[:stored])&4294967295
        def _u16(v): return (v&65535).to_bytes(2,"little")
        def _u32(v): return (v&4294967295).to_bytes(4,"little")
        filename_field=name.encode()[:13].ljust(13,b"\x00")
        nul_padding=13-len(name.encode()[:13])
        archive_comment_offset=(34+56+data_block_bytes
                                if archive_comment else 0)
        entry_comment_offset=(34+56+data_block_bytes
                              if entry_comment else 0)
        archive_header=(_u32(0xFDC4A7DC)+_u32(34)+_u32(0)
                        +bytes([2,10])
                        +_u32(archive_comment_offset)
                        +_u16(archive_comment)+bytes(12)+bytes(2))
        assert len(archive_header)==34
        entry_header=(_u32(0xFDC4A7DC)+_u32(0)+_u32(34)
                      +_u16(0x0021)+_u16(0)+_u16(crc16)
                      +_u32(stored)+_u32(stored)
                      +bytes([2,10,deleted,0])
                      +_u32(entry_comment_offset)
                      +_u16(entry_comment)
                      +filename_field+bytes([var_dir,0])
                      +_u32(crc32)+bytes(1))
        assert len(entry_header)==56
        header_size=90
        header_block_each=56
        header_block_bytes=34+56*n_entries
        end_bytes=extra_bytes+extended_bytes
        total_bytes=(header_block_bytes+data_block_bytes
                     +end_bytes)
        checksum=crc16
        archive_size=total_bytes
        B=8*total_bytes
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        elif archive_excluded:
            B=8*(total_bytes-34); total_bytes=total_bytes-34
        elif entry_excluded:
            B=8*(total_bytes-56*n_entries)
            total_bytes=total_bytes-56*n_entries
        elif crc_excluded:
            B=8*(total_bytes-6*n_entries)
            total_bytes=total_bytes-6*n_entries
        elif datetime_excluded:
            B=8*(total_bytes-4*n_entries)
            total_bytes=total_bytes-4*n_entries
        elif reserved_excluded:
            B=8*(total_bytes-12); total_bytes=total_bytes-12
        header=B-payload
        header_bytes=total_bytes-data_block_bytes
        control_total=8*header_block_bytes
        lit_payload_total=0
        short_total=byte_pad_bits
        field_split=[34,56]
        archive_fields=[0xFDC4A7DC,34,0,2,10,
                        archive_comment_offset,archive_comment,12,2]
        entry_fields=[0xFDC4A7DC,0,34,0x0021,0,crc16,
                      stored,stored,2,10,deleted,0,
                      entry_comment_offset,entry_comment,
                      name,nul_padding,var_dir,0,crc32,1]
        header_fields=[archive_fields,entry_fields]
        container_bytes=[field_split,data_bytes,stored,
                         total_bytes,n_entries,90,
                         [crc16,crc32],header_fields,name,
                         method,dict_bytes,n_entries,extra_bytes,
                         entry_data,extended_bytes,method,
                         0xFDC4A7DC]
        entries=[]; _bs=0
        for cnt,db in zip(counts,entry_data):
            entries.append((_bs,cnt,db,db)); _bs+=cnt
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        dec_ok=True; covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec==tokens and len(packed)==
                        (N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[e[0]//4096 if n_entries>1 else 0,
                        e[0]+1,e[0]+e[1],e[1],e[1],0,0,
                        header_bytes,e[2],0,e[1],0,0,e[1],0]
                       for e in entries]
        block_sizes=[e[1] for e in entries]
        block_starts=[e[0] for e in entries]
        block_headers=[header_bytes]*len(entries)
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=lit_payload_total,
                    short_total=short_total,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=n_entries,block_size=4096,
                    block_sizes=block_sizes,
                    block_starts=block_starts,
                    block_headers=block_headers,
                    n_chunks=n_entries,
                    chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([short_total],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([header_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=header_bytes,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,
                    padding=short_total,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_block_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=0,
                    end_bytes=end_bytes,record_pad=0,
                    total_bytes=total_bytes,chksum=crc16)
    def _pak_encode(tokens,fmt="primary",multi_file4096=False,
                   container_excluded=False,
                   archive_excluded=False,
                   directory_excluded=False,
                   filename_excluded=False,
                   offlen_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
            raw_data=bytes(index[t]&255 for t in tokens)
        elif data_mode=="utf8":
            raw_data=b"".join(t.encode()+b"\n" for t in tokens)
            data_bytes=len(raw_data); data_bits=8*data_bytes
            dict_bytes=0
        elif data_mode=="dict":
            dict_raw=b"".join(a.encode()+b"\n" for a in alpha)
            dict_bytes=len(dict_raw)
            raw_data=dict_raw+bytes(packed)
            data_bytes=len(raw_data); data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0; raw_data=bytes(packed)
        byte_pad_bits=data_bytes*8-data_bits
        name="identifiers"; method=0
        extra_bytes=0; extended_bytes=0; ext_size=0
        dir_before=False
        stored=data_bytes; payload=data_bits
        if fmt=="short":
            name="x"
        elif fmt=="name56":
            name="identifiers"+"x"*45
        elif fmt=="truncated101":
            name="i"*56
        elif fmt=="dir-before":
            dir_before=True
        if multi_file4096 and data_mode=="packed":
            counts=[min(4096,N-bs) for bs in range(0,N,4096)] \
                if N else [0]
        else:
            counts=[N]
        n_entries=len(counts)
        entry_data=[]
        for cnt in counts:
            if data_mode=="packed" and n_entries>1:
                db=(cnt*Wlit+7)//8
            else:
                db=stored
            entry_data.append(db)
        data_block_bytes=sum(entry_data)
        # PAK archive: 12-byte header (PACK + dir offset/len),
        # stored data, 64-byte directory entry per file
        # (56-byte filename field + offset u32 + length u32 LE).
        def _u32(v): return (v&4294967295).to_bytes(4,"little")
        filename_field=name.encode()[:56].ljust(56,b"\x00")
        nul_padding=56-len(name.encode()[:56])
        dir_len=64*n_entries
        if dir_before:
            dir_offset=12; first_file_offset=12+dir_len
        else:
            dir_offset=12+data_block_bytes; first_file_offset=12
        file_offsets=[]; _off=first_file_offset
        for db in entry_data:
            file_offsets.append(_off); _off+=db
        archive_header=b"PACK"+_u32(dir_offset)+_u32(dir_len)
        assert len(archive_header)==12
        directory=b"".join(filename_field+_u32(o)+_u32(db)
                           for o,db in zip(file_offsets,entry_data))
        assert len(directory)==dir_len
        header_size=76
        header_block_each=64
        header_block_bytes=12+64*n_entries
        end_bytes=0
        total_bytes=header_block_bytes+data_block_bytes
        archive_size=total_bytes
        B=8*total_bytes
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        elif archive_excluded:
            B=8*(total_bytes-12); total_bytes=total_bytes-12
        elif directory_excluded:
            B=8*(total_bytes-64*n_entries)
            total_bytes=total_bytes-64*n_entries
        elif filename_excluded:
            B=8*(total_bytes-56*n_entries)
            total_bytes=total_bytes-56*n_entries
        elif offlen_excluded:
            B=8*(total_bytes-8*n_entries)
            total_bytes=total_bytes-8*n_entries
        header=B-payload
        header_bytes=total_bytes-data_block_bytes
        control_total=8*header_block_bytes
        lit_payload_total=0
        short_total=byte_pad_bits
        field_split=[12,64]
        archive_fields=["PACK",dir_offset,dir_len]
        entry_fields=[name,nul_padding,file_offsets[0] if file_offsets else 12,
                      entry_data[0] if entry_data else stored]
        header_fields=[archive_fields,entry_fields]
        container_bytes=[field_split,data_bytes,stored,
                         total_bytes,n_entries,76,
                         [dir_offset,dir_len],header_fields,name,
                         method,dict_bytes,n_entries,extra_bytes,
                         entry_data,extended_bytes,method,
                         "PACK"]
        entries=[]; _bs=0
        for cnt,db in zip(counts,entry_data):
            entries.append((_bs,cnt,db,db)); _bs+=cnt
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        dec_ok=True; covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec==tokens and len(packed)==
                        (N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[e[0]//4096 if n_entries>1 else 0,
                        e[0]+1,e[0]+e[1],e[1],e[1],0,0,
                        header_bytes,e[2],0,e[1],0,0,e[1],0]
                       for e in entries]
        block_sizes=[e[1] for e in entries]
        block_starts=[e[0] for e in entries]
        block_headers=[header_bytes]*len(entries)
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=lit_payload_total,
                    short_total=short_total,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=n_entries,block_size=4096,
                    block_sizes=block_sizes,
                    block_starts=block_starts,
                    block_headers=block_headers,
                    n_chunks=n_entries,
                    chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([short_total],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([header_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=header_bytes,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,
                    padding=short_total,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_block_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=0,
                    end_bytes=end_bytes,record_pad=0,
                    total_bytes=total_bytes,chksum=dir_offset)
    def _wad_encode(tokens,fmt="primary",multi_file4096=False,
                   container_excluded=False,
                   archive_excluded=False,
                   directory_excluded=False,
                   filename_excluded=False,
                   offlen_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
            raw_data=bytes(index[t]&255 for t in tokens)
        elif data_mode=="utf8":
            raw_data=b"".join(t.encode()+b"\n" for t in tokens)
            data_bytes=len(raw_data); data_bits=8*data_bytes
            dict_bytes=0
        elif data_mode=="dict":
            dict_raw=b"".join(a.encode()+b"\n" for a in alpha)
            dict_bytes=len(dict_raw)
            raw_data=dict_raw+bytes(packed)
            data_bytes=len(raw_data); data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0; raw_data=bytes(packed)
        byte_pad_bits=data_bytes*8-data_bits
        name="IDENTIFI"; method=0; magic="PWAD"
        extra_bytes=0; extended_bytes=0; ext_size=0
        dir_before=False
        stored=data_bytes; payload=data_bits
        if fmt=="iwad":
            magic="IWAD"
        elif fmt=="short":
            name="X"
        elif fmt=="lower":
            name="identifi"
        elif fmt=="truncated11":
            name="identifiers".upper()[:8]
        elif fmt=="dir-before":
            dir_before=True
        if multi_file4096 and data_mode=="packed":
            counts=[min(4096,N-bs) for bs in range(0,N,4096)] \
                if N else [0]
        else:
            counts=[N]
        n_entries=len(counts)
        entry_data=[]
        for cnt in counts:
            if data_mode=="packed" and n_entries>1:
                db=(cnt*Wlit+7)//8
            else:
                db=stored
            entry_data.append(db)
        data_block_bytes=sum(entry_data)
        # WAD archive: 12-byte header (PWAD + numlumps i32 LE
        # + infotableofs i32 LE), lump data, 16-byte directory
        # entry per lump (filepos i32 + size i32 LE + 8-byte name).
        def _i32(v): return int(v).to_bytes(4,"little",signed=True)
        filename_field=name.encode()[:8].ljust(8,b"\x00")
        nul_padding=8-len(name.encode()[:8])
        dir_len=16*n_entries
        if dir_before:
            dir_offset=12; first_file_offset=12+dir_len
        else:
            dir_offset=12+data_block_bytes; first_file_offset=12
        infotableofs=dir_offset
        file_offsets=[]; _off=first_file_offset
        for db in entry_data:
            file_offsets.append(_off); _off+=db
        archive_header=magic.encode()+_i32(n_entries)+_i32(infotableofs)
        assert len(archive_header)==12
        directory=b"".join(_i32(o)+_i32(db)+filename_field
                           for o,db in zip(file_offsets,entry_data))
        assert len(directory)==dir_len
        header_size=28
        header_block_each=16
        header_block_bytes=12+16*n_entries
        end_bytes=0
        total_bytes=header_block_bytes+data_block_bytes
        archive_size=total_bytes
        B=8*total_bytes
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        elif archive_excluded:
            B=8*(total_bytes-12); total_bytes=total_bytes-12
        elif directory_excluded:
            B=8*(total_bytes-16*n_entries)
            total_bytes=total_bytes-16*n_entries
        elif filename_excluded:
            B=8*(total_bytes-8*n_entries)
            total_bytes=total_bytes-8*n_entries
        elif offlen_excluded:
            B=8*(total_bytes-8*n_entries)
            total_bytes=total_bytes-8*n_entries
        header=B-payload
        header_bytes=total_bytes-data_block_bytes
        control_total=8*header_block_bytes
        lit_payload_total=0
        short_total=byte_pad_bits
        field_split=[12,16]
        archive_fields=[magic,n_entries,infotableofs]
        entry_fields=[file_offsets[0] if file_offsets else 12,
                      entry_data[0] if entry_data else stored,
                      name,nul_padding]
        header_fields=[archive_fields,entry_fields]
        container_bytes=[field_split,data_bytes,stored,
                         total_bytes,n_entries,28,
                         [infotableofs,dir_len],header_fields,name,
                         method,dict_bytes,n_entries,extra_bytes,
                         entry_data,extended_bytes,method,
                         magic]
        entries=[]; _bs=0
        for cnt,db in zip(counts,entry_data):
            entries.append((_bs,cnt,db,db)); _bs+=cnt
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        dec_ok=True; covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec==tokens and len(packed)==
                        (N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[e[0]//4096 if n_entries>1 else 0,
                        e[0]+1,e[0]+e[1],e[1],e[1],0,0,
                        header_bytes,e[2],0,e[1],0,0,e[1],0]
                       for e in entries]
        block_sizes=[e[1] for e in entries]
        block_starts=[e[0] for e in entries]
        block_headers=[header_bytes]*len(entries)
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=lit_payload_total,
                    short_total=short_total,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=n_entries,block_size=4096,
                    block_sizes=block_sizes,
                    block_starts=block_starts,
                    block_headers=block_headers,
                    n_chunks=n_entries,
                    chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([short_total],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([header_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=header_bytes,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,
                    padding=short_total,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_block_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=0,
                    end_bytes=end_bytes,record_pad=0,
                    total_bytes=total_bytes,chksum=infotableofs)
    def _grp_encode(tokens,fmt="primary",multi_file4096=False,
                   container_excluded=False,
                   archive_excluded=False,
                   directory_excluded=False,
                   filename_excluded=False,
                   offlen_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
            raw_data=bytes(index[t]&255 for t in tokens)
        elif data_mode=="utf8":
            raw_data=b"".join(t.encode()+b"\n" for t in tokens)
            data_bytes=len(raw_data); data_bits=8*data_bytes
            dict_bytes=0
        elif data_mode=="dict":
            dict_raw=b"".join(a.encode()+b"\n" for a in alpha)
            dict_bytes=len(dict_raw)
            raw_data=dict_raw+bytes(packed)
            data_bytes=len(raw_data); data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0; raw_data=bytes(packed)
        byte_pad_bits=data_bytes*8-data_bits
        name="IDENTIFI.DAT"; method=0; magic="KenSilverman"
        extra_bytes=0; extended_bytes=0; ext_size=0
        dir_after=False
        stored=data_bytes; payload=data_bits
        if fmt=="lower-sig":
            magic="kensilverman"
        elif fmt=="short":
            name="X.DAT"
        elif fmt=="lower":
            name="identifi.dat"
        elif fmt=="truncated12":
            name="IDENTIFIER.D"
        elif fmt=="dir-after":
            dir_after=True
        if multi_file4096 and data_mode=="packed":
            counts=[min(4096,N-bs) for bs in range(0,N,4096)] \
                if N else [0]
        else:
            counts=[N]
        n_entries=len(counts)
        entry_data=[]
        for cnt in counts:
            if data_mode=="packed" and n_entries>1:
                db=(cnt*Wlit+7)//8
            else:
                db=stored
            entry_data.append(db)
        data_block_bytes=sum(entry_data)
        # GRP archive: 16-byte header (12-byte KenSilverman
        # signature + numfiles i32 LE), 16-byte directory entry
        # per file (12-byte name field + size i32 LE), file data.
        def _i32(v): return int(v).to_bytes(4,"little",signed=True)
        filename_field=name.encode()[:12].ljust(12,b"\x00")
        nul_padding=12-len(name.encode()[:12])
        dir_len=16*n_entries
        if dir_after:
            first_file_offset=16; dir_offset=16+data_block_bytes
        else:
            dir_offset=16; first_file_offset=16+dir_len
        infotableofs=dir_offset
        file_offsets=[]; _off=first_file_offset
        for db in entry_data:
            file_offsets.append(_off); _off+=db
        archive_header=magic.encode()+_i32(n_entries)
        assert len(archive_header)==16
        directory=b"".join(filename_field+_i32(db)
                           for db in entry_data)
        assert len(directory)==dir_len
        header_size=32
        header_block_each=16
        header_block_bytes=16+16*n_entries
        end_bytes=0
        total_bytes=header_block_bytes+data_block_bytes
        archive_size=total_bytes
        B=8*total_bytes
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        elif archive_excluded:
            B=8*(total_bytes-16); total_bytes=total_bytes-16
        elif directory_excluded:
            B=8*(total_bytes-16*n_entries)
            total_bytes=total_bytes-16*n_entries
        elif filename_excluded:
            B=8*(total_bytes-12*n_entries)
            total_bytes=total_bytes-12*n_entries
        elif offlen_excluded:
            B=8*(total_bytes-4*n_entries)
            total_bytes=total_bytes-4*n_entries
        header=B-payload
        header_bytes=total_bytes-data_block_bytes
        control_total=8*header_block_bytes
        lit_payload_total=0
        short_total=byte_pad_bits
        field_split=[16,16]
        archive_fields=[magic,n_entries]
        entry_fields=[name,nul_padding,
                      entry_data[0] if entry_data else stored]
        header_fields=[archive_fields,entry_fields]
        container_bytes=[field_split,data_bytes,stored,
                         total_bytes,n_entries,32,
                         [infotableofs,dir_len],header_fields,name,
                         method,dict_bytes,n_entries,extra_bytes,
                         entry_data,extended_bytes,method,
                         magic]
        entries=[]; _bs=0
        for cnt,db in zip(counts,entry_data):
            entries.append((_bs,cnt,db,db)); _bs+=cnt
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        dec_ok=True; covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec==tokens and len(packed)==
                        (N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[e[0]//4096 if n_entries>1 else 0,
                        e[0]+1,e[0]+e[1],e[1],e[1],0,0,
                        header_bytes,e[2],0,e[1],0,0,e[1],0]
                       for e in entries]
        block_sizes=[e[1] for e in entries]
        block_starts=[e[0] for e in entries]
        block_headers=[header_bytes]*len(entries)
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=lit_payload_total,
                    short_total=short_total,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=n_entries,block_size=4096,
                    block_sizes=block_sizes,
                    block_starts=block_starts,
                    block_headers=block_headers,
                    n_chunks=n_entries,
                    chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([short_total],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([header_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=header_bytes,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,
                    padding=short_total,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_block_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=0,
                    end_bytes=end_bytes,record_pad=0,
                    total_bytes=total_bytes,chksum=infotableofs)
    def _hog_encode(tokens,fmt="primary",multi_file4096=False,
                   container_excluded=False,
                   archive_excluded=False,
                   directory_excluded=False,
                   filename_excluded=False,
                   offlen_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
            raw_data=bytes(index[t]&255 for t in tokens)
        elif data_mode=="utf8":
            raw_data=b"".join(t.encode()+b"\n" for t in tokens)
            data_bytes=len(raw_data); data_bits=8*data_bytes
            dict_bytes=0
        elif data_mode=="dict":
            dict_raw=b"".join(a.encode()+b"\n" for a in alpha)
            dict_bytes=len(dict_raw)
            raw_data=dict_raw+bytes(packed)
            data_bytes=len(raw_data); data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0; raw_data=bytes(packed)
        byte_pad_bits=data_bytes*8-data_bits
        name="IDENTIFIERS.D"; method=0; magic="DHF"
        extra_bytes=0; extended_bytes=0; ext_size=0
        dir_after=False
        stored=data_bytes; payload=data_bits
        if fmt=="lower-sig":
            magic="dhf"
        elif fmt=="short":
            name="X.DAT"
        elif fmt=="lower":
            name="identifiers.d"
        elif fmt=="full12":
            name="IDENTIFIER.D"
        elif fmt=="dir-after":
            dir_after=True
        if multi_file4096 and data_mode=="packed":
            counts=[min(4096,N-bs) for bs in range(0,N,4096)] \
                if N else [0]
        else:
            counts=[N]
        n_entries=len(counts)
        entry_data=[]
        for cnt in counts:
            if data_mode=="packed" and n_entries>1:
                db=(cnt*Wlit+7)//8
            else:
                db=stored
            entry_data.append(db)
        data_block_bytes=sum(entry_data)
        # HOG archive: 7-byte header (3-byte DHF signature +
        # numfiles i32 LE), 17-byte directory entry per file
        # (13-byte name field + size i32 LE), file data.
        def _i32(v): return int(v).to_bytes(4,"little",signed=True)
        filename_field=name.encode()[:13].ljust(13,b"\x00")
        nul_padding=13-len(name.encode()[:13])
        dir_len=17*n_entries
        if dir_after:
            first_file_offset=7; dir_offset=7+data_block_bytes
        else:
            dir_offset=7; first_file_offset=7+dir_len
        infotableofs=dir_offset
        file_offsets=[]; _off=first_file_offset
        for db in entry_data:
            file_offsets.append(_off); _off+=db
        archive_header=magic.encode()+_i32(n_entries)
        assert len(archive_header)==7
        directory=b"".join(filename_field+_i32(db)
                           for db in entry_data)
        assert len(directory)==dir_len
        header_size=24
        header_block_each=7
        header_block_bytes=7+17*n_entries
        end_bytes=0
        total_bytes=header_block_bytes+data_block_bytes
        archive_size=total_bytes
        B=8*total_bytes
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        elif archive_excluded:
            B=8*(total_bytes-7); total_bytes=total_bytes-7
        elif directory_excluded:
            B=8*(total_bytes-17*n_entries)
            total_bytes=total_bytes-17*n_entries
        elif filename_excluded:
            B=8*(total_bytes-13*n_entries)
            total_bytes=total_bytes-13*n_entries
        elif offlen_excluded:
            B=8*(total_bytes-4*n_entries)
            total_bytes=total_bytes-4*n_entries
        header=B-payload
        header_bytes=total_bytes-data_block_bytes
        control_total=8*header_block_bytes
        lit_payload_total=0
        short_total=byte_pad_bits
        field_split=[7,17]
        archive_fields=[magic,n_entries]
        entry_fields=[name,nul_padding,
                      entry_data[0] if entry_data else stored]
        header_fields=[archive_fields,entry_fields]
        container_bytes=[field_split,data_bytes,stored,
                         total_bytes,n_entries,24,
                         [infotableofs,dir_len],header_fields,name,
                         method,dict_bytes,n_entries,extra_bytes,
                         entry_data,extended_bytes,method,
                         magic]
        entries=[]; _bs=0
        for cnt,db in zip(counts,entry_data):
            entries.append((_bs,cnt,db,db)); _bs+=cnt
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        dec_ok=True; covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec==tokens and len(packed)==
                        (N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[e[0]//4096 if n_entries>1 else 0,
                        e[0]+1,e[0]+e[1],e[1],e[1],0,0,
                        header_bytes,e[2],0,e[1],0,0,e[1],0]
                       for e in entries]
        block_sizes=[e[1] for e in entries]
        block_starts=[e[0] for e in entries]
        block_headers=[header_bytes]*len(entries)
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=lit_payload_total,
                    short_total=short_total,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=n_entries,block_size=4096,
                    block_sizes=block_sizes,
                    block_starts=block_starts,
                    block_headers=block_headers,
                    n_chunks=n_entries,
                    chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([short_total],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([header_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=header_bytes,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,
                    padding=short_total,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_block_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=0,
                    end_bytes=end_bytes,record_pad=0,
                    total_bytes=total_bytes,chksum=infotableofs)
    def _hqx_encode(tokens,fmt="primary",
                   container_excluded=False,
                   banner_excluded=False,
                   colons_lfs_excluded=False,
                   header_excluded=False,
                   crcs_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
            raw_data=bytes(index[t]&255 for t in tokens)
        elif data_mode=="utf8":
            raw_data=b"".join(t.encode()+b"\n" for t in tokens)
            data_bytes=len(raw_data); data_bits=8*data_bytes
            dict_bytes=0
        elif data_mode=="dict":
            dict_raw=b"".join(a.encode()+b"\n" for a in alpha)
            dict_bytes=len(dict_raw)
            raw_data=dict_raw+bytes(packed)
            data_bytes=len(raw_data); data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0; raw_data=bytes(packed)
        byte_pad_bits=data_bytes*8-data_bits
        name="IDENTIFIERS.DAT"; typ="TEXT"; creator="????"
        version=0; flags=0; method=0
        resource=raw_data if fmt=="resource-copy" else b""
        if fmt=="short": name="X.DAT"
        elif fmt=="lower": name="identifiers.dat"
        elif fmt=="type-creator": typ="BINA"; creator="MUSE"
        def _crc16(data):
            crc=0
            for b in data:
                crc^=b<<8
                for _ in range(8):
                    crc=((crc<<1)^0x1021)&0xffff if crc&0x8000 else (crc<<1)&0xffff
            return crc
        def _u16(v): return int(v).to_bytes(2,"big")
        def _u32(v): return int(v).to_bytes(4,"big")
        header_pre=(bytes([len(name.encode())])+name.encode()+
                    bytes([version])+typ.encode()+creator.encode()+
                    _u16(flags)+_u32(len(raw_data))+_u32(len(resource)))
        header_crc=_crc16(header_pre)
        data_crc=_crc16(raw_data); resource_crc=_crc16(resource)
        header_bin=header_pre+_u16(header_crc)
        if crcs_excluded:
            binary=header_pre+raw_data+resource
        elif header_excluded:
            binary=raw_data+_u16(data_crc)+resource+_u16(resource_crc)
        else:
            binary=(header_bin+raw_data+_u16(data_crc)+resource+
                    _u16(resource_crc))
        binary_bytes=len(binary)
        escaped=sum(1 for b in binary if b==0x90)
        if fmt=="run-rle":
            rle=bytearray(); i=0
            while i<len(binary):
                j=i+1
                while j<len(binary) and binary[j]==binary[i]: j+=1
                run=j-i; b=binary[i]
                if run>=4:
                    # first byte literal (escaped if 0x90), then
                    # 0x90+(count-1) repeat marker (labelled)
                    if b==0x90: rle+=bytes([0x90,0x00])
                    else: rle.append(b)
                    rle+=bytes([0x90,run-1])
                else:
                    for _ in range(run):
                        rle.append(b)
                        if b==0x90: rle.append(0x00)
                i=j
            rle=bytes(rle)
        else:
            rle=bytearray()
            for b in binary:
                rle.append(b)
                if b==0x90: rle.append(0x00)
            rle=bytes(rle)
        rle_bytes=len(rle); rle_expansion=rle_bytes-binary_bytes
        alphabet='!"#$%&\'()*+,-012345689@ABCDEFGHIJKLMNPQRSTUVXYZ[`abcdefhijklmpqr'
        assert len(alphabet)==64
        encoded_chars=(8*rle_bytes+5)//6
        six_pad_bits=encoded_chars*6-8*rle_bytes
        chars=[]; acc=0; nbits=0
        for b in rle:
            acc=(acc<<8)|b; nbits+=8
            while nbits>=6:
                nbits-=6; chars.append(alphabet[(acc>>nbits)&63])
                acc&=(1<<nbits)-1 if nbits else 0
        if nbits:
            chars.append(alphabet[(acc<<(6-nbits))&63])
        encoded="".join(chars)
        assert len(encoded)==encoded_chars
        banner="(This file must be converted with BinHex 4.0)"
        wrap=64
        if fmt=="wrap32": wrap=32
        elif fmt=="wrap128": wrap=128
        elif fmt=="unwrapped": wrap=max(1,encoded_chars)
        lines=[encoded[i:i+wrap] for i in range(0,encoded_chars,wrap)] or [""]
        line_count=len(lines)
        eol="\r\n" if fmt=="crlf" else "\n"
        if colons_lfs_excluded:
            text=banner+encoded
        elif fmt=="no-banner" or banner_excluded:
            text=":"+eol.join(lines)+eol+":"+eol
        elif fmt=="banner-no-lf":
            text=banner+":"+eol.join(lines)+eol+":"+eol
        else:
            text=banner+eol+":"+eol.join(lines)+eol+":"+eol
        total_bytes=len(text.encode())
        B=8*total_bytes
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        payload=data_bits; header=B-payload
        control_total=B-8*data_bytes
        if container_excluded: control_total=0
        split=[len(banner),1,1,encoded_chars,line_count,line_count,1,1]
        header_fields=[len(name.encode()),name,version,typ,creator,
                       flags,len(raw_data),len(resource),header_crc,
                       data_crc,resource_crc]
        container_bytes=[split,header_fields,binary_bytes,rle_bytes,
                         escaped,rle_expansion,encoded_chars,
                         six_pad_bits,total_bytes,1,
                         [37,data_bytes,len(resource)],
                         [name,typ,creator],name,method,dict_bytes,1,0,
                         [data_bytes],0,method,"BinHex 4.0"]
        # decode verification (labelled rendering)
        dec_ok=True
        try:
            body=text
            if colons_lfs_excluded:
                assert body.startswith(banner); enc=body[len(banner):]
            else:
                enc=body.replace("\r\n","\n")
                if fmt=="no-banner" or banner_excluded:
                    assert enc.startswith(":"); enc=enc[1:]
                elif fmt=="banner-no-lf":
                    assert enc.startswith(banner+":"); enc=enc[len(banner)+1:]
                else:
                    assert enc.startswith(banner+"\n:")
                    enc=enc[len(banner)+2:]
                assert enc.endswith("\n:\n"); enc=enc[:-3].replace("\n","")
            assert enc==encoded
            rev={c:i for i,c in enumerate(alphabet)}
            acc=0; nbits=0; rle_dec=bytearray()
            for c in enc:
                acc=(acc<<6)|rev[c]; nbits+=6
                while nbits>=8:
                    nbits-=8; rle_dec.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            assert bytes(rle_dec)==rle
            out=bytearray(); i=0
            while i<len(rle_dec):
                b=rle_dec[i]
                if b==0x90:
                    assert i+1<len(rle_dec); nxt=rle_dec[i+1]
                    if nxt==0: out.append(0x90)
                    else:
                        assert out; out.extend([out[-1]]*nxt)
                    i+=2
                else:
                    out.append(b); i+=1
            assert bytes(out)==binary
            if not header_excluded and not crcs_excluded:
                assert binary[:35]==header_pre
                assert int.from_bytes(binary[35:37],"big")==header_crc
                assert _crc16(binary[:35])==header_crc
                off=37; assert binary[off:off+data_bytes]==raw_data; off+=data_bytes
                assert int.from_bytes(binary[off:off+2],"big")==data_crc; off+=2
                assert binary[off:off+len(resource)]==resource; off+=len(resource)
                assert int.from_bytes(binary[off:off+2],"big")==resource_crc; off+=2
                assert off==len(binary)
        except Exception:
            dec_ok=False
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec_ok and dec==tokens and
                        len(packed)==(N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[0,1,N,N,N,0,0,total_bytes-data_bytes,
                        data_bytes,0,N,0,0,N,0]]
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=0,
                    short_total=byte_pad_bits,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=1,block_size=4096,
                    block_sizes=[N],block_starts=[0],
                    block_headers=[total_bytes-data_bytes],
                    n_chunks=1,chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([byte_pad_bits],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([total_bytes-data_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=total_bytes-data_bytes,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,padding=byte_pad_bits,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=0,end_bytes=0,record_pad=0,
                    total_bytes=total_bytes,chksum=header_crc)
    def _uue_encode(tokens,fmt="primary",
                   container_excluded=False,
                   header_end_excluded=False,
                   length_excluded=False,
                   lfs_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
            raw_data=bytes(index[t]&255 for t in tokens)
        elif data_mode=="utf8":
            raw_data=b"".join(t.encode()+b"\n" for t in tokens)
            data_bytes=len(raw_data); data_bits=8*data_bytes
            dict_bytes=0
        elif data_mode=="dict":
            dict_raw=b"".join(a.encode()+b"\n" for a in alpha)
            dict_bytes=len(dict_raw)
            raw_data=dict_raw+bytes(packed)
            data_bytes=len(raw_data); data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0; raw_data=bytes(packed)
        byte_pad_bits=data_bytes*8-data_bits
        mode="644"; name="IDENTIFIERS.DAT"; chunk_size=45
        if fmt=="mode600": mode="600"
        elif fmt=="mode755": mode="755"
        elif fmt=="short": name="X.DAT"
        elif fmt=="lower": name="identifiers.dat"
        elif fmt=="chunk15": chunk_size=15
        elif fmt=="chunk30": chunk_size=30
        elif fmt=="chunk60": chunk_size=60
        backtick=(fmt=="backtick")
        eol=b"\r\n" if fmt=="crlf" else b"\n"
        header_line=("begin "+mode+" "+name).encode()+eol
        chunks=[raw_data[i:i+chunk_size]
                for i in range(0,data_bytes,chunk_size)]
        n_chunks=len(chunks)
        full_chunks=sum(1 for c in chunks if len(c)==chunk_size)
        final_len=(len(chunks[-1]) if chunks and
                   len(chunks[-1])<chunk_size else 0)
        group_pad=sum((-len(c))%3 for c in chunks)
        encoded_chars=sum(4*((len(c)+2)//3) for c in chunks)
        lines=[]
        for c in chunks:
            enc=bytearray()
            for i in range(0,len(c),3):
                grp=c[i:i+3]
                grp=grp+b"\x00"*((-len(grp))%3)
                val=int.from_bytes(grp,"big")
                for shift in (18,12,6,0):
                    g=(val>>shift)&63
                    enc.append(96 if (backtick and g==0) else 32+g)
            lines.append(bytes([32+len(c)])+bytes(enc)+eol)
        zero_line=(b"`" if backtick else b" ")+eol
        end_line=b"end"+eol
        if fmt=="no-header-end" or header_end_excluded:
            text=b"".join(lines)+zero_line
        else:
            text=header_line+b"".join(lines)+zero_line+end_line
        total_bytes=len(text)
        if length_excluded:
            total_bytes-=n_chunks+1
        if lfs_excluded:
            total_bytes-=(len(eol)*(n_chunks+3) if not
                          header_end_excluded else
                          len(eol)*(n_chunks+1))
        B=8*total_bytes
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        payload=data_bits; header=B-payload
        control_total=B-8*data_bytes
        if container_excluded: control_total=0
        split=[len(header_line)-len(eol),len(eol),n_chunks,
               encoded_chars,n_chunks*len(eol),len(zero_line),
               len(end_line),chunk_size,full_chunks,final_len,
               group_pad,encoded_chars-data_bytes]
        header_fields=[mode,name,len(header_line),chunk_size,
                       n_chunks,full_chunks,final_len,group_pad,
                       encoded_chars,total_bytes,data_bytes]
        container_bytes=[split,header_fields,data_bytes,
                         total_bytes,n_chunks,encoded_chars,
                         group_pad,byte_pad_bits,data_bits,
                         1,[len(header_line),data_bytes,
                            len(zero_line)+len(end_line)],
                         [mode,name,chunk_size],name,0,
                         dict_bytes,1,0,[data_bytes],0,0,
                         "uuencode"]
        # decode verification of the pinned rendering
        dec_ok=True
        try:
            body=text
            if not (fmt=="no-header-end" or header_end_excluded):
                assert body.startswith(header_line)
                body=body[len(header_line):]
                assert body.endswith(end_line)
                body=body[:-len(end_line)]
            assert body.endswith(zero_line)
            body=body[:-len(zero_line)]
            raw_lines=body.split(eol)
            if raw_lines and raw_lines[-1]==b"":
                raw_lines=raw_lines[:-1]
            assert len(raw_lines)==n_chunks
            dec_data=bytearray()
            for line,chunk in zip(raw_lines,chunks):
                assert line[0]==32+len(chunk)
                enc=line[1:]
                assert len(enc)==4*((len(chunk)+2)//3)
                out=bytearray()
                for i in range(0,len(enc),4):
                    val=0
                    for ch in enc[i:i+4]:
                        g=0 if (backtick and ch==96) else ch-32
                        assert 0<=g<=63
                        val=(val<<6)|g
                    out+=val.to_bytes(3,"big")
                assert bytes(out[:len(chunk)])==chunk
                assert bytes(out[len(chunk):])==b"\x00"*((-len(chunk))%3)
                dec_data+=out[:len(chunk)]
            assert bytes(dec_data)==raw_data
        except Exception:
            dec_ok=False
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec_ok and dec==tokens and
                        len(packed)==(N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[0,1,N,N,N,0,0,total_bytes-data_bytes,
                        data_bytes,0,N,0,0,N,0]]
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=0,
                    short_total=byte_pad_bits,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=1,block_size=4096,
                    block_sizes=[N],block_starts=[0],
                    block_headers=[total_bytes-data_bytes],
                    n_chunks=n_chunks,chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([byte_pad_bits],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([total_bytes-data_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=total_bytes-data_bytes,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,padding=byte_pad_bits,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=0,end_bytes=0,record_pad=0,
                    total_bytes=total_bytes,chksum=0)
    def _xxe_encode(tokens,fmt="primary",
                   container_excluded=False,
                   header_end_excluded=False,
                   length_excluded=False,
                   lfs_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
            raw_data=bytes(index[t]&255 for t in tokens)
        elif data_mode=="utf8":
            raw_data=b"".join(t.encode()+b"\n" for t in tokens)
            data_bytes=len(raw_data); data_bits=8*data_bytes
            dict_bytes=0
        elif data_mode=="dict":
            dict_raw=b"".join(a.encode()+b"\n" for a in alpha)
            dict_bytes=len(dict_raw)
            raw_data=dict_raw+bytes(packed)
            data_bytes=len(raw_data); data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0; raw_data=bytes(packed)
        byte_pad_bits=data_bytes*8-data_bits
        mode="644"; name="IDENTIFIERS.DAT"; chunk_size=45
        if fmt=="mode600": mode="600"
        elif fmt=="mode755": mode="755"
        elif fmt=="short": name="X.DAT"
        elif fmt=="lower": name="identifiers.dat"
        elif fmt=="chunk15": chunk_size=15
        elif fmt=="chunk30": chunk_size=30
        elif fmt=="chunk60": chunk_size=60
        uue_alpha=(fmt=="uue")
        XXE_ALPHA="+-0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz"
        eol=b"\r\n" if fmt=="crlf" else b"\n"
        header_line=("begin "+mode+" "+name).encode()+eol
        chunks=[raw_data[i:i+chunk_size]
                for i in range(0,data_bytes,chunk_size)]
        n_chunks=len(chunks)
        full_chunks=sum(1 for c in chunks if len(c)==chunk_size)
        final_len=(len(chunks[-1]) if chunks and
                   len(chunks[-1])<chunk_size else 0)
        group_pad=sum((-len(c))%3 for c in chunks)
        encoded_chars=sum(4*((len(c)+2)//3) for c in chunks)
        lines=[]
        for c in chunks:
            enc=bytearray()
            for i in range(0,len(c),3):
                grp=c[i:i+3]
                grp=grp+b"\x00"*((-len(grp))%3)
                val=int.from_bytes(grp,"big")
                for shift in (18,12,6,0):
                    g=(val>>shift)&63
                    enc.append((32+g) if uue_alpha else ord(XXE_ALPHA[g]))
            lines.append(bytes([(32+len(c)) if uue_alpha else ord(XXE_ALPHA[len(c)])])+bytes(enc)+eol)
        zero_line=(b" " if uue_alpha else b"+")+eol
        end_line=b"end"+eol
        if fmt=="no-header-end" or header_end_excluded:
            text=b"".join(lines)+zero_line
        else:
            text=header_line+b"".join(lines)+zero_line+end_line
        total_bytes=len(text)
        if length_excluded:
            total_bytes-=n_chunks+1
        if lfs_excluded:
            total_bytes-=(len(eol)*(n_chunks+3) if not
                          header_end_excluded else
                          len(eol)*(n_chunks+1))
        B=8*total_bytes
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        payload=data_bits; header=B-payload
        control_total=B-8*data_bytes
        if container_excluded: control_total=0
        split=[len(header_line)-len(eol),len(eol),n_chunks,
               encoded_chars,n_chunks*len(eol),len(zero_line),
               len(end_line),chunk_size,full_chunks,final_len,
               group_pad,encoded_chars-data_bytes]
        header_fields=[mode,name,len(header_line),chunk_size,
                       n_chunks,full_chunks,final_len,group_pad,
                       encoded_chars,total_bytes,data_bytes,XXE_ALPHA]
        container_bytes=[split,header_fields,data_bytes,
                         total_bytes,n_chunks,encoded_chars,
                         group_pad,byte_pad_bits,data_bits,
                         1,[len(header_line),data_bytes,
                            len(zero_line)+len(end_line)],
                         [mode,name,chunk_size],name,0,
                         dict_bytes,1,0,[data_bytes],0,0,
                         "xxencode"]
        # decode verification of the pinned rendering
        dec_ok=True
        try:
            body=text
            if not (fmt=="no-header-end" or header_end_excluded):
                assert body.startswith(header_line)
                body=body[len(header_line):]
                assert body.endswith(end_line)
                body=body[:-len(end_line)]
            assert body.endswith(zero_line)
            body=body[:-len(zero_line)]
            raw_lines=body.split(eol)
            if raw_lines and raw_lines[-1]==b"":
                raw_lines=raw_lines[:-1]
            assert len(raw_lines)==n_chunks
            dec_data=bytearray()
            for line,chunk in zip(raw_lines,chunks):
                assert line[0]==((32+len(chunk)) if uue_alpha else ord(XXE_ALPHA[len(chunk)]))
                enc=line[1:]
                assert len(enc)==4*((len(chunk)+2)//3)
                out=bytearray()
                for i in range(0,len(enc),4):
                    val=0
                    for ch in enc[i:i+4]:
                        g=(ch-32) if uue_alpha else XXE_ALPHA.index(chr(ch))
                        assert 0<=g<=63
                        val=(val<<6)|g
                    out+=val.to_bytes(3,"big")
                assert bytes(out[:len(chunk)])==chunk
                assert bytes(out[len(chunk):])==b"\x00"*((-len(chunk))%3)
                dec_data+=out[:len(chunk)]
            assert bytes(dec_data)==raw_data
        except Exception:
            dec_ok=False
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec_ok and dec==tokens and
                        len(packed)==(N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[0,1,N,N,N,0,0,total_bytes-data_bytes,
                        data_bytes,0,N,0,0,N,0]]
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=0,
                    short_total=byte_pad_bits,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=1,block_size=4096,
                    block_sizes=[N],block_starts=[0],
                    block_headers=[total_bytes-data_bytes],
                    n_chunks=n_chunks,chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([byte_pad_bits],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([total_bytes-data_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=total_bytes-data_bytes,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,padding=byte_pad_bits,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=0,end_bytes=0,record_pad=0,
                    total_bytes=total_bytes,chksum=0)
    def _yenc_encode(tokens,fmt="primary",
                   container_excluded=False,
                   header_footer_excluded=False,
                   escapes_excluded=False,
                   crlfs_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        import binascii as _binascii
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
            raw_data=bytes(index[t]&255 for t in tokens)
        elif data_mode=="utf8":
            raw_data=b"".join(t.encode()+b"\n" for t in tokens)
            data_bytes=len(raw_data); data_bits=8*data_bytes
            dict_bytes=0
        elif data_mode=="dict":
            dict_raw=b"".join(a.encode()+b"\n" for a in alpha)
            dict_bytes=len(dict_raw)
            raw_data=dict_raw+bytes(packed)
            data_bytes=len(raw_data); data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0; raw_data=bytes(packed)
        byte_pad_bits=data_bytes*8-data_bits
        line_width=128; name="IDENTIFIERS.DAT"
        if fmt=="line64": line_width=64
        elif fmt=="line256": line_width=256
        elif fmt=="short": name="X.DAT"
        elif fmt=="lower": name="identifiers.dat"
        eol=b"\n" if fmt=="lf" else b"\r\n"
        crc32=_binascii.crc32(raw_data)&4294967295
        crc_hex="%08x"%crc32
        if fmt=="part":
            header_line=("=ybegin part=1 total=1 line=%d size=%d name=%s"
                         %(line_width,data_bytes,name)).encode()+eol
        else:
            header_line=("=ybegin line=%d size=%d name=%s"
                         %(line_width,data_bytes,name)).encode()+eol
        if fmt=="pcrc":
            footer_line=("=yend size=%d pcrc32=%s crc32=%s"
                         %(data_bytes,crc_hex,crc_hex)).encode()+eol
        else:
            footer_line=("=yend size=%d crc32=%s"
                         %(data_bytes,crc_hex)).encode()+eol
        emitted=bytearray(); unescaped=0; escapes=0
        line_start_escapes=0; critical_escapes=0
        for b in raw_data:
            c=(b+42)%256
            at_start=(len(emitted)%line_width==0)
            crit=c in (0,10,13,61)
            if fmt=="tab": crit=crit or c==9
            ls=(at_start and c in (32,46)
                and fmt!="no-line-start")
            if crit or ls:
                emitted.append(61); emitted.append((c+64)%256)
                escapes+=1
                if ls and not crit: line_start_escapes+=1
                if crit: critical_escapes+=1
            else:
                emitted.append(c); unescaped+=1
        emitted=bytes(emitted); emitted_len=len(emitted)
        n_lines=((emitted_len+line_width-1)//line_width
                 if emitted_len else 0)
        enc_lines=b"".join(
            emitted[i:i+line_width]+eol
            for i in range(0,emitted_len,line_width))
        if fmt=="no-header-footer":
            text=enc_lines
        else:
            text=header_line+enc_lines+footer_line
        total_bytes=len(text)
        if header_footer_excluded:
            total_bytes-=(len(header_line)+len(footer_line))
        if escapes_excluded:
            total_bytes-=escapes
        if crlfs_excluded:
            total_bytes-=len(eol)*(n_lines+2)
        B=8*total_bytes
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        payload=data_bits; header=B-payload
        control_total=B-8*data_bytes
        if container_excluded: control_total=0
        split=[len(header_line)-len(eol),len(eol),unescaped,
               escapes,escapes,line_start_escapes,
               n_lines*len(eol),len(footer_line)-len(eol),
               len(eol),line_width,emitted_len,n_lines,
               escapes,critical_escapes,crc32,data_bytes]
        header_fields=[line_width,name,data_bytes,
                       len(header_line),len(footer_line),
                       crc_hex,emitted_len,n_lines,escapes,
                       line_start_escapes,unescaped,
                       total_bytes]
        container_bytes=[split,header_fields,data_bytes,
                         total_bytes,n_lines,emitted_len,
                         escapes,byte_pad_bits,data_bits,
                         1,[len(header_line),
                            emitted_len+n_lines*len(eol),
                            len(footer_line)],
                         [line_width,name,data_bytes],name,0,
                         dict_bytes,1,0,[data_bytes],0,0,
                         "yenc"]
        # decode verification of the pinned rendering
        dec_ok=True
        try:
            body=text
            if fmt!="no-header-footer":
                assert body.startswith(header_line)
                body=body[len(header_line):]
                assert body.endswith(footer_line)
                body=body[:-len(footer_line)]
            if body:
                assert body.endswith(eol)
                raw_lines=body[:-len(eol)].split(eol)
            else:
                raw_lines=[]
            assert len(raw_lines)==n_lines
            for ln in raw_lines[:-1]:
                assert len(ln)==line_width
            if raw_lines:
                assert 0<len(raw_lines[-1])<=line_width
            stream=b"".join(raw_lines)
            assert len(stream)==emitted_len
            dec_data=bytearray(); i=0
            while i<len(stream):
                ch=stream[i]
                if ch==61:
                    c=(stream[i+1]-64)%256; i+=2
                else:
                    c=ch; i+=1
                dec_data.append((c-42)%256)
            assert bytes(dec_data)==raw_data
            assert len(dec_data)==data_bytes
            assert (_binascii.crc32(bytes(dec_data))
                    &4294967295)==crc32
        except Exception:
            dec_ok=False
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec_ok and dec==tokens and
                        len(packed)==(N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[0,1,N,N,N,0,0,total_bytes-data_bytes,
                        data_bytes,0,N,0,0,N,0]]
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=0,
                    short_total=byte_pad_bits,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=1,block_size=4096,
                    block_sizes=[N],block_starts=[0],
                    block_headers=[total_bytes-data_bytes],
                    n_chunks=n_lines,chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([byte_pad_bits],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([total_bytes-data_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=total_bytes-data_bytes,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,padding=byte_pad_bits,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=0,end_bytes=0,record_pad=0,
                    total_bytes=total_bytes,chksum=crc32)
    def _base64_encode(tokens,fmt="primary",
                   container_excluded=False,
                   header_footer_excluded=False,
                   padding_excluded=False,
                   crlfs_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
            raw_data=bytes(index[t]&255 for t in tokens)
        elif data_mode=="utf8":
            raw_data=b"".join(t.encode()+b"\n" for t in tokens)
            data_bytes=len(raw_data); data_bits=8*data_bytes
            dict_bytes=0
        elif data_mode=="dict":
            dict_raw=b"".join(a.encode()+b"\n" for a in alpha)
            dict_bytes=len(dict_raw)
            raw_data=dict_raw+bytes(packed)
            data_bytes=len(raw_data); data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0; raw_data=bytes(packed)
        byte_pad_bits=data_bytes*8-data_bits
        line_width=64; label="IDENTIFIERS"
        alphabet=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
                  "abcdefghijklmnopqrstuvwxyz0123456789+/")
        if fmt=="line76": line_width=76
        elif fmt=="line32": line_width=32
        elif fmt=="nowrap": line_width=0
        elif fmt=="urlsafe":
            alphabet=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
                      "abcdefghijklmnopqrstuvwxyz0123456789-_")
        elif fmt=="lower": label="identifiers"
        elif fmt=="longlabel": label="IDENTIFIERS DATA"
        eol=b"\n" if fmt=="lf" else b"\r\n"
        if fmt=="lower":
            header_line=("-----begin %s-----"%label).encode()+eol
            footer_line=("-----end %s-----"%label).encode()+eol
        else:
            header_line=("-----BEGIN %s-----"%label).encode()+eol
            footer_line=("-----END %s-----"%label).encode()+eol
        # RFC 4648 encoding, 3 bytes to 4 chars
        enc_chars=[]; padding_chars=0; groups=0
        for i in range(0,data_bytes,3):
            chunk=raw_data[i:i+3]; groups+=1
            b0=chunk[0]
            b1=chunk[1] if len(chunk)>1 else 0
            b2=chunk[2] if len(chunk)>2 else 0
            vals=[b0>>2,((b0&3)<<4)|(b1>>4),
                  ((b1&15)<<2)|(b2>>6),b2&63]
            take=len(chunk)+1
            for j in range(4):
                if j<take: enc_chars.append(alphabet[vals[j]])
                else:
                    enc_chars.append("="); padding_chars+=1
        if fmt=="nopad":
            enc_chars=[c for c in enc_chars if c!="="]
        encoded="".join(enc_chars).encode()
        encoded_total=len(encoded)
        encoded_data_chars=encoded_total-(0 if fmt=="nopad"
                                          else padding_chars)
        if encoded_total==0:
            n_lines=0
        elif line_width==0:
            n_lines=1
        else:
            n_lines=(encoded_total+line_width-1)//line_width
        if line_width==0:
            enc_lines=encoded+eol if encoded else b""
        else:
            enc_lines=b"".join(
                encoded[i:i+line_width]+eol
                for i in range(0,encoded_total,line_width))
        if fmt=="no-header-footer":
            text=enc_lines
        else:
            text=header_line+enc_lines+footer_line
        total_bytes=len(text)
        if header_footer_excluded:
            total_bytes-=(len(header_line)+len(footer_line))
        if padding_excluded:
            total_bytes-=padding_chars
        if crlfs_excluded:
            total_bytes-=len(eol)*(n_lines+2)
        B=8*total_bytes
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        payload=data_bits; header=B-payload
        control_total=B-8*data_bytes
        if container_excluded: control_total=0
        split=[len(header_line)-len(eol),len(eol),
               encoded_data_chars,padding_chars,encoded_total,
               line_width,n_lines*len(eol),
               len(footer_line)-len(eol),len(eol),
               len(text),n_lines,data_bytes,data_bits,
               byte_pad_bits,64,groups]
        header_fields=[line_width,label,len(header_line),
                       len(footer_line),encoded_total,
                       padding_chars,n_lines,data_bytes,
                       len(text),alphabet,groups,byte_pad_bits]
        container_bytes=[split,header_fields,data_bytes,
                         total_bytes,n_lines,encoded_total,
                         padding_chars,byte_pad_bits,data_bits,
                         1,[len(header_line),
                            encoded_total+n_lines*len(eol),
                            len(footer_line)],
                         [line_width,label,data_bytes],label,0,
                         dict_bytes,1,0,[data_bytes],0,0,
                         "base64"]
        # decode verification of the pinned rendering
        dec_ok=True
        try:
            body=text
            if fmt!="no-header-footer":
                assert body.startswith(header_line)
                body=body[len(header_line):]
                assert body.endswith(footer_line)
                body=body[:-len(footer_line)]
            if body:
                assert body.endswith(eol)
                raw_lines=body[:-len(eol)].split(eol)
            else:
                raw_lines=[]
            assert len(raw_lines)==n_lines
            if line_width:
                for ln in raw_lines[:-1]:
                    assert len(ln)==line_width
                if raw_lines:
                    assert 0<len(raw_lines[-1])<=line_width
            stream=b"".join(raw_lines)
            assert len(stream)==encoded_total
            s=stream.decode()
            assert all(c in alphabet+"=" for c in s)
            if fmt=="nopad":
                assert "=" not in s
                s=s+"="*((-len(s))%4)
            else:
                assert len(s)%4==0
                pad=len(s)-len(s.rstrip("="))
                assert pad==padding_chars and pad in (0,1,2)
                assert "=" not in s.rstrip("=")
            rev={c:i for i,c in enumerate(alphabet)}
            dec_data=bytearray()
            for i in range(0,len(s),4):
                g=s[i:i+4]
                vals=[rev[c] if c!="=" else 0 for c in g]
                triple=[(vals[0]<<2)|(vals[1]>>4),
                        ((vals[1]&15)<<4)|(vals[2]>>2),
                        ((vals[2]&3)<<6)|vals[3]]
                take=3-(len(g)-len(g.rstrip("=")))
                dec_data+=bytes(triple[:take])
            assert bytes(dec_data)==raw_data
            assert len(dec_data)==data_bytes
        except Exception:
            dec_ok=False
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec_ok and dec==tokens and
                        len(packed)==(N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[0,1,N,N,N,0,0,total_bytes-data_bytes,
                        data_bytes,0,N,0,0,N,0]]
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=0,
                    short_total=byte_pad_bits,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=1,block_size=4096,
                    block_sizes=[N],block_starts=[0],
                    block_headers=[total_bytes-data_bytes],
                    n_chunks=n_lines,chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([byte_pad_bits],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([total_bytes-data_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=total_bytes-data_bytes,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,padding=byte_pad_bits,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=0,end_bytes=0,record_pad=0,
                    total_bytes=total_bytes,chksum=padding_chars)
    def _base32_encode(tokens,fmt="primary",
                   container_excluded=False,
                   header_footer_excluded=False,
                   padding_excluded=False,
                   crlfs_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
            raw_data=bytes(index[t]&255 for t in tokens)
        elif data_mode=="utf8":
            raw_data=b"".join(t.encode()+b"\n" for t in tokens)
            data_bytes=len(raw_data); data_bits=8*data_bytes
            dict_bytes=0
        elif data_mode=="dict":
            dict_raw=b"".join(a.encode()+b"\n" for a in alpha)
            dict_bytes=len(dict_raw)
            raw_data=dict_raw+bytes(packed)
            data_bytes=len(raw_data); data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0; raw_data=bytes(packed)
        byte_pad_bits=data_bytes*8-data_bits
        line_width=64; label="IDENTIFIERS"
        alphabet="ABCDEFGHIJKLMNOPQRSTUVWXYZ234567"
        if fmt=="line56": line_width=56
        elif fmt=="line40": line_width=40
        elif fmt=="nowrap": line_width=0
        elif fmt=="hex":
            alphabet="0123456789ABCDEFGHIJKLMNOPQRSTUV"
        elif fmt=="longlabel": label="IDENTIFIERS DATA"
        eol=b"\n" if fmt=="lf" else b"\r\n"
        header_line=("-----BEGIN %s-----"%label).encode()+eol
        footer_line=("-----END %s-----"%label).encode()+eol
        # RFC 4648 base32 encoding, 5 bytes to 8 chars
        enc_chars=[]; padding_chars=0; groups=0
        for i in range(0,data_bytes,5):
            chunk=raw_data[i:i+5]; groups+=1
            vals=[]
            acc=0
            for byte in chunk: acc=(acc<<8)|byte
            acc<<=(5-len(chunk))*8
            for j in range(8):
                vals.append((acc>>(35-5*j))&31)
            take={1:2,2:4,3:5,4:7,5:8}[len(chunk)]
            for j in range(8):
                if j<take: enc_chars.append(alphabet[vals[j]])
                else:
                    enc_chars.append("="); padding_chars+=1
        if fmt=="lowerenc":
            enc_chars=[c.lower() if c!="=" else c for c in enc_chars]
        if fmt=="nopad":
            enc_chars=[c for c in enc_chars if c!="="]
        encoded="".join(enc_chars).encode()
        encoded_total=len(encoded)
        encoded_data_chars=encoded_total-(0 if fmt=="nopad"
                                          else padding_chars)
        if encoded_total==0:
            n_lines=0
        elif line_width==0:
            n_lines=1
        else:
            n_lines=(encoded_total+line_width-1)//line_width
        if line_width==0:
            enc_lines=encoded+eol if encoded else b""
        else:
            enc_lines=b"".join(
                encoded[i:i+line_width]+eol
                for i in range(0,encoded_total,line_width))
        if fmt=="no-header-footer":
            text=enc_lines
        else:
            text=header_line+enc_lines+footer_line
        total_bytes=len(text)
        if header_footer_excluded:
            total_bytes-=(len(header_line)+len(footer_line))
        if padding_excluded:
            total_bytes-=padding_chars
        if crlfs_excluded:
            total_bytes-=len(eol)*(n_lines+2)
        B=8*total_bytes
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        payload=data_bits; header=B-payload
        control_total=B-8*data_bytes
        if container_excluded: control_total=0
        split=[len(header_line)-len(eol),len(eol),
               encoded_data_chars,padding_chars,encoded_total,
               line_width,n_lines*len(eol),
               len(footer_line)-len(eol),len(eol),
               len(text),n_lines,data_bytes,data_bits,
               byte_pad_bits,32,groups]
        header_fields=[line_width,label,len(header_line),
                       len(footer_line),encoded_total,
                       padding_chars,n_lines,data_bytes,
                       len(text),alphabet,groups,byte_pad_bits]
        container_bytes=[split,header_fields,data_bytes,
                         total_bytes,n_lines,encoded_total,
                         padding_chars,byte_pad_bits,data_bits,
                         1,[len(header_line),
                            encoded_total+n_lines*len(eol),
                            len(footer_line)],
                         [line_width,label,data_bytes],label,0,
                         dict_bytes,1,0,[data_bytes],0,0,
                         "base32"]
        # decode verification of the pinned rendering
        dec_ok=True
        try:
            body=text
            if fmt!="no-header-footer":
                assert body.startswith(header_line)
                body=body[len(header_line):]
                assert body.endswith(footer_line)
                body=body[:-len(footer_line)]
            if body:
                assert body.endswith(eol)
                raw_lines=body[:-len(eol)].split(eol)
            else:
                raw_lines=[]
            assert len(raw_lines)==n_lines
            if line_width:
                for ln in raw_lines[:-1]:
                    assert len(ln)==line_width
                if raw_lines:
                    assert 0<len(raw_lines[-1])<=line_width
            stream=b"".join(raw_lines)
            assert len(stream)==encoded_total
            s=stream.decode()
            assert all(c in alphabet+alphabet.lower()+"=" for c in s)
            if fmt=="nopad":
                assert "=" not in s
                s=s+"="*((-len(s))%8)
            else:
                assert len(s)%8==0
                pad=len(s)-len(s.rstrip("="))
                assert pad==padding_chars and pad in (0,1,3,4,6)
                assert "=" not in s.rstrip("=")
            if fmt=="lowerenc":
                assert s==s.lower()
                s=s.upper()
            rev={c:i for i,c in enumerate(alphabet)}
            dec_data=bytearray()
            for i in range(0,len(s),8):
                g=s[i:i+8]
                pad=len(g)-len(g.rstrip("="))
                take={0:5,1:4,3:3,4:2,6:1}[pad]
                acc=0
                for c in g:
                    acc=(acc<<5)|(rev[c] if c!="=" else 0)
                dec_data+=acc.to_bytes(5,"big")[:take]
            assert bytes(dec_data)==raw_data
            assert len(dec_data)==data_bytes
        except Exception:
            dec_ok=False
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec_ok and dec==tokens and
                        len(packed)==(N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[0,1,N,N,N,0,0,total_bytes-data_bytes,
                        data_bytes,0,N,0,0,N,0]]
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=0,
                    short_total=byte_pad_bits,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=1,block_size=4096,
                    block_sizes=[N],block_starts=[0],
                    block_headers=[total_bytes-data_bytes],
                    n_chunks=n_lines,chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([byte_pad_bits],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([total_bytes-data_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=total_bytes-data_bytes,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,padding=byte_pad_bits,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=0,end_bytes=0,record_pad=0,
                    total_bytes=total_bytes,chksum=padding_chars)
    def _base16_encode(tokens,fmt="primary",
                   container_excluded=False,
                   header_footer_excluded=False,
                   padding_excluded=False,
                   crlfs_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
            raw_data=bytes(index[t]&255 for t in tokens)
        elif data_mode=="utf8":
            raw_data=b"".join(t.encode()+b"\n" for t in tokens)
            data_bytes=len(raw_data); data_bits=8*data_bytes
            dict_bytes=0
        elif data_mode=="dict":
            dict_raw=b"".join(a.encode()+b"\n" for a in alpha)
            dict_bytes=len(dict_raw)
            raw_data=dict_raw+bytes(packed)
            data_bytes=len(raw_data); data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0; raw_data=bytes(packed)
        byte_pad_bits=data_bytes*8-data_bits
        line_width=64; label="IDENTIFIERS"
        alphabet="0123456789ABCDEF"
        if fmt=="line56": line_width=56
        elif fmt=="line40": line_width=40
        elif fmt=="nowrap": line_width=0
        elif fmt=="longlabel": label="IDENTIFIERS DATA"
        eol=b"\n" if fmt=="lf" else b"\r\n"
        header_line=("-----BEGIN %s-----"%label).encode()+eol
        footer_line=("-----END %s-----"%label).encode()+eol
        # RFC 4648 base16: 1 byte to 2 chars, no padding
        pairs=["%02X"%b for b in raw_data]
        if fmt=="lowerenc": pairs=[p.lower() for p in pairs]
        if fmt=="space": enc=" ".join(pairs)
        elif fmt=="colon": enc=":".join(pairs)
        elif fmt=="0x": enc="".join("0x"+p for p in pairs)
        else: enc="".join(pairs)
        encoded=enc.encode()
        encoded_total=len(encoded)
        padding_chars=0; groups=data_bytes
        encoded_data_chars=2*data_bytes
        if encoded_total==0:
            n_lines=0
        elif line_width==0:
            n_lines=1
        else:
            n_lines=(encoded_total+line_width-1)//line_width
        if line_width==0:
            enc_lines=encoded+eol if encoded else b""
        else:
            enc_lines=b"".join(
                encoded[i:i+line_width]+eol
                for i in range(0,encoded_total,line_width))
        if fmt=="no-header-footer":
            text=enc_lines
        else:
            text=header_line+enc_lines+footer_line
        total_bytes=len(text)
        if header_footer_excluded:
            total_bytes-=(len(header_line)+len(footer_line))
        if crlfs_excluded:
            total_bytes-=len(eol)*(n_lines+2)
        B=8*total_bytes
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        payload=data_bits; header=B-payload
        control_total=B-8*data_bytes
        if container_excluded: control_total=0
        split=[len(header_line)-len(eol),len(eol),
               encoded_data_chars,padding_chars,encoded_total,
               line_width,n_lines*len(eol),
               len(footer_line)-len(eol),len(eol),
               len(text),n_lines,data_bytes,data_bits,
               byte_pad_bits,16,groups]
        header_fields=[line_width,label,len(header_line),
                       len(footer_line),encoded_total,
                       padding_chars,n_lines,data_bytes,
                       len(text),alphabet,groups,byte_pad_bits]
        container_bytes=[split,header_fields,data_bytes,
                         total_bytes,n_lines,encoded_total,
                         padding_chars,byte_pad_bits,data_bits,
                         1,[len(header_line),
                            encoded_total+n_lines*len(eol),
                            len(footer_line)],
                         [line_width,label,data_bytes],label,0,
                         dict_bytes,1,0,[data_bytes],0,0,
                         "base16"]
        dec_ok=True
        try:
            body=text
            if fmt!="no-header-footer":
                assert body.startswith(header_line)
                body=body[len(header_line):]
                assert body.endswith(footer_line)
                body=body[:-len(footer_line)]
            if body:
                assert body.endswith(eol)
                raw_lines=body[:-len(eol)].split(eol)
            else:
                raw_lines=[]
            assert len(raw_lines)==n_lines
            if line_width:
                for ln in raw_lines[:-1]:
                    assert len(ln)==line_width
                if raw_lines:
                    assert 0<len(raw_lines[-1])<=line_width
            stream=b"".join(raw_lines)
            assert len(stream)==encoded_total
            s=stream.decode()
            if fmt=="space":
                assert s==" ".join(s.split(" ")) if s else True
                s=s.replace(" ","")
            elif fmt=="colon":
                s=s.replace(":","")
            elif fmt=="0x":
                assert len(s)%4==0
                assert all(s[i:i+2]=="0x" for i in range(0,len(s),4))
                s="".join(s[i+2:i+4] for i in range(0,len(s),4))
            assert len(s)==encoded_data_chars and len(s)%2==0
            if fmt=="lowerenc":
                assert s==s.lower(); s=s.upper()
            assert all(c in alphabet for c in s)
            dec_data=bytes(int(s[i:i+2],16) for i in range(0,len(s),2))
            assert dec_data==raw_data
            assert len(dec_data)==data_bytes
        except Exception:
            dec_ok=False
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec_ok and dec==tokens and
                        len(packed)==(N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[0,1,N,N,N,0,0,total_bytes-data_bytes,
                        data_bytes,0,N,0,0,N,0]]
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=0,
                    short_total=byte_pad_bits,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=1,block_size=4096,
                    block_sizes=[N],block_starts=[0],
                    block_headers=[total_bytes-data_bytes],
                    n_chunks=n_lines,chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([byte_pad_bits],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([total_bytes-data_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=total_bytes-data_bytes,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,padding=byte_pad_bits,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=0,end_bytes=0,record_pad=0,
                    total_bytes=total_bytes,chksum=padding_chars)
    def _base85_encode(tokens,fmt="primary",
                   container_excluded=False,
                   header_footer_excluded=False,
                   padding_excluded=False,
                   crlfs_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
            raw_data=bytes(index[t]&255 for t in tokens)
        elif data_mode=="utf8":
            raw_data=b"".join(t.encode()+b"\n" for t in tokens)
            data_bytes=len(raw_data); data_bits=8*data_bytes
            dict_bytes=0
        elif data_mode=="dict":
            dict_raw=b"".join(a.encode()+b"\n" for a in alpha)
            dict_bytes=len(dict_raw)
            raw_data=dict_raw+bytes(packed)
            data_bytes=len(raw_data); data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0; raw_data=bytes(packed)
        byte_pad_bits=data_bytes*8-data_bits
        line_width=64; label="IDENTIFIERS"
        alphabet="".join(chr(33+i) for i in range(85))
        if fmt=="line56": line_width=56
        elif fmt=="line40": line_width=40
        elif fmt=="nowrap": line_width=0
        elif fmt=="longlabel": label="IDENTIFIERS DATA"
        eol=b"\n" if fmt=="lf" else b"\r\n"
        if fmt=="adobe":
            header_line=b"<~"; footer_line=b"~>"
        else:
            header_line=("-----BEGIN %s-----"%label).encode()+eol
            footer_line=("-----END %s-----"%label).encode()+eol
        header_eol=len(eol) if header_line.endswith(eol) else 0
        footer_eol=len(eol) if footer_line.endswith(eol) else 0
        # Ascii85: 4-byte BE group to 5 chars chr(33+digit);
        # partial r bytes zero-padded, r+1 chars; no z unless fmt z
        group_strs=[]; z_groups=0
        for gi in range(0,data_bytes,4):
            chunk=raw_data[gi:gi+4]; rlen=len(chunk)
            if fmt=="z" and rlen==4 and chunk==b"\x00\x00\x00\x00":
                group_strs.append("z"); z_groups+=1; continue
            val=int.from_bytes(chunk.ljust(4,b"\x00"),"big")
            digs=[]
            for _ in range(5):
                digs.append(val%85); val//=85
            enc5="".join(chr(33+d) for d in reversed(digs))
            group_strs.append(enc5 if rlen==4 else enc5[:rlen+1])
        if fmt=="space": enc=" ".join(group_strs)
        else: enc="".join(group_strs)
        encoded=enc.encode()
        encoded_total=len(encoded)
        groups=(data_bytes+3)//4
        rem=data_bytes%4
        padding_chars=0 if rem==0 else 4-rem
        encoded_data_chars=sum(len(g) for g in group_strs)
        if encoded_total==0:
            n_lines=0
        elif line_width==0:
            n_lines=1
        else:
            n_lines=(encoded_total+line_width-1)//line_width
        if line_width==0:
            enc_lines=encoded+eol if encoded else b""
        else:
            enc_lines=b"".join(
                encoded[i:i+line_width]+eol
                for i in range(0,encoded_total,line_width))
        if fmt=="no-header-footer":
            text=enc_lines
        else:
            text=header_line+enc_lines+footer_line
        total_bytes=len(text)
        if header_footer_excluded:
            total_bytes-=(len(header_line)+len(footer_line))
        if crlfs_excluded:
            total_bytes-=(len(eol)*n_lines+header_eol+footer_eol)
        B=8*total_bytes
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        payload=data_bits; header=B-payload
        control_total=B-8*data_bytes
        if container_excluded: control_total=0
        split=[len(header_line)-header_eol,header_eol,
               encoded_data_chars,padding_chars,encoded_total,
               line_width,n_lines*len(eol),
               len(footer_line)-footer_eol,footer_eol,
               len(text),n_lines,data_bytes,data_bits,
               byte_pad_bits,85,groups]
        header_fields=[line_width,label,len(header_line),
                       len(footer_line),encoded_total,
                       padding_chars,n_lines,data_bytes,
                       len(text),alphabet,groups,byte_pad_bits]
        container_bytes=[split,header_fields,data_bytes,
                         total_bytes,n_lines,encoded_total,
                         padding_chars,byte_pad_bits,data_bits,
                         1,[len(header_line),
                            encoded_total+n_lines*len(eol),
                            len(footer_line)],
                         [line_width,label,data_bytes],label,z_groups,
                         dict_bytes,1,0,[data_bytes],0,0,
                         "base85"]
        dec_ok=True
        try:
            body=text
            if fmt!="no-header-footer":
                assert body.startswith(header_line)
                body=body[len(header_line):]
                assert body.endswith(footer_line)
                body=body[:-len(footer_line)]
            if body:
                assert body.endswith(eol)
                raw_lines=body[:-len(eol)].split(eol)
            else:
                raw_lines=[]
            assert len(raw_lines)==n_lines
            if line_width:
                for ln in raw_lines[:-1]:
                    assert len(ln)==line_width
                if raw_lines:
                    assert 0<len(raw_lines[-1])<=line_width
            stream=b"".join(raw_lines)
            assert len(stream)==encoded_total
            s=stream.decode()
            if fmt=="space":
                parts=s.split(" ") if s else []
                assert parts==group_strs
                s="".join(parts)
            assert len(s)==encoded_data_chars
            dec_data=bytearray(); pos=0
            while pos<len(s):
                if s[pos]=="z":
                    assert fmt=="z"
                    dec_data+=b"\x00\x00\x00\x00"; pos+=1; continue
                take=min(5,len(s)-pos)
                seg=s[pos:pos+take]
                assert all("!"<=c<="u" for c in seg)
                if take==5:
                    val=0
                    for c in seg: val=val*85+(ord(c)-33)
                    assert val<256**4
                    dec_data+=val.to_bytes(4,"big")
                else:
                    assert take>=2 and pos+take==len(s)
                    rlen2=take-1
                    padded=seg+"u"*(5-take)
                    val=0
                    for c in padded: val=val*85+(ord(c)-33)
                    assert val<256**4
                    chunk=val.to_bytes(4,"big")[:rlen2]
                    # truncation rule: re-encoding chunk gives seg
                    val2=int.from_bytes(chunk.ljust(4,b"\x00"),"big")
                    digs=[]
                    for _ in range(5):
                        digs.append(val2%85); val2//=85
                    assert "".join(chr(33+d) for d in reversed(digs))[:rlen2+1]==seg
                    dec_data+=chunk
                pos+=take
            dec_data=bytes(dec_data)
            assert dec_data==raw_data
            assert len(dec_data)==data_bytes
        except Exception:
            dec_ok=False
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec_ok and dec==tokens and
                        len(packed)==(N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[0,1,N,N,N,0,0,total_bytes-data_bytes,
                        data_bytes,0,N,0,0,N,0]]
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=0,
                    short_total=byte_pad_bits,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=1,block_size=4096,
                    block_sizes=[N],block_starts=[0],
                    block_headers=[total_bytes-data_bytes],
                    n_chunks=n_lines,chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([byte_pad_bits],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([total_bytes-data_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=total_bytes-data_bytes,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,padding=byte_pad_bits,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=0,end_bytes=0,record_pad=0,
                    total_bytes=total_bytes,chksum=padding_chars)
    def _base58_encode(tokens,fmt="primary",
                   container_excluded=False,
                   header_footer_excluded=False,
                   padding_excluded=False,
                   crlfs_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
            raw_data=bytes(index[t]&255 for t in tokens)
        elif data_mode=="utf8":
            raw_data=b"".join(t.encode()+b"\n" for t in tokens)
            data_bytes=len(raw_data); data_bits=8*data_bytes
            dict_bytes=0
        elif data_mode=="dict":
            dict_raw=b"".join(a.encode()+b"\n" for a in alpha)
            dict_bytes=len(dict_raw)
            raw_data=dict_raw+bytes(packed)
            data_bytes=len(raw_data); data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0; raw_data=bytes(packed)
        byte_pad_bits=data_bytes*8-data_bits
        line_width=64; label="IDENTIFIERS"
        alphabet=("123456789ABCDEFGHJKLMNPQRSTUVWXYZ"
                  "abcdefghijkmnopqrstuvwxyz")
        if fmt=="line56": line_width=56
        elif fmt=="line40": line_width=40
        elif fmt=="nowrap": line_width=0
        elif fmt=="longlabel": label="IDENTIFIERS DATA"
        elif fmt=="flickr":
            alphabet=("123456789abcdefghijkmnopqrstuvwxyz"
                      "ABCDEFGHJKLMNPQRSTUVWXYZ")
        elif fmt=="ripple":
            alphabet=("rpshnaf39wBUDNEGHJKLM4PQRST7VWXYZ2bcde"
                      "Cg65jkm8oFqi1tuvAxyz")
        assert len(alphabet)==58 and len(set(alphabet))==58
        eol=b"\n" if fmt=="lf" else b"\r\n"
        header_line=("-----BEGIN %s-----"%label).encode()+eol
        footer_line=("-----END %s-----"%label).encode()+eol
        header_eol=len(eol); footer_eol=len(eol)
        # Base58: leading 0x00 bytes -> leading alphabet[0]
        # chars; rest one big-endian integer, MSD first.
        # fmt check: Base58Check-style 4-byte double-SHA256
        # checksum appended to data before encoding (labelled).
        raw_for_enc=raw_data
        checksum_bytes=0
        if fmt=="check":
            raw_for_enc=raw_data+hashlib.sha256(
                hashlib.sha256(raw_data).digest()).digest()[:4]
            checksum_bytes=4
        leading_zero_bytes=0
        for b in raw_for_enc:
            if b==0: leading_zero_bytes+=1
            else: break
        val=int.from_bytes(raw_for_enc,"big") if raw_for_enc else 0
        digs=[]
        while val>0:
            val,rem58=divmod(val,58); digs.append(alphabet[rem58])
        significant="".join(reversed(digs))
        enc_plain=alphabet[0]*leading_zero_bytes+significant
        group_strs=[enc_plain[i:i+8]
                    for i in range(0,len(enc_plain),8)]
        if fmt=="space": enc=" ".join(group_strs)
        else: enc=enc_plain
        encoded=enc.encode()
        encoded_total=len(encoded)
        groups=len(group_strs)
        padding_chars=leading_zero_bytes
        encoded_data_chars=len(significant)
        if encoded_total==0:
            n_lines=0
        elif line_width==0:
            n_lines=1
        else:
            n_lines=(encoded_total+line_width-1)//line_width
        if line_width==0:
            enc_lines=encoded+eol if encoded else b""
        else:
            enc_lines=b"".join(
                encoded[i:i+line_width]+eol
                for i in range(0,encoded_total,line_width))
        if fmt=="no-header-footer":
            text=enc_lines
        else:
            text=header_line+enc_lines+footer_line
        total_bytes=len(text)
        if header_footer_excluded:
            total_bytes-=(len(header_line)+len(footer_line))
        if crlfs_excluded:
            total_bytes-=(len(eol)*n_lines+header_eol+footer_eol)
        B=8*total_bytes
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        payload=data_bits; header=B-payload
        control_total=B-8*data_bytes
        if container_excluded: control_total=0
        split=[len(header_line)-header_eol,header_eol,
               encoded_data_chars,padding_chars,encoded_total,
               line_width,n_lines*len(eol),
               len(footer_line)-footer_eol,footer_eol,
               len(text),n_lines,data_bytes,data_bits,
               byte_pad_bits,58,groups]
        header_fields=[line_width,label,len(header_line),
                       len(footer_line),encoded_total,
                       padding_chars,n_lines,data_bytes,
                       len(text),alphabet,groups,byte_pad_bits]
        container_bytes=[split,header_fields,data_bytes,
                         total_bytes,n_lines,encoded_total,
                         padding_chars,byte_pad_bits,data_bits,
                         1,[len(header_line),
                            encoded_total+n_lines*len(eol),
                            len(footer_line)],
                         [line_width,label,data_bytes],label,leading_zero_bytes,
                         dict_bytes,1,0,[data_bytes],0,0,
                         "base58"]
        dec_ok=True
        try:
            body=text
            if fmt!="no-header-footer":
                assert body.startswith(header_line)
                body=body[len(header_line):]
                assert body.endswith(footer_line)
                body=body[:-len(footer_line)]
            if body:
                assert body.endswith(eol)
                raw_lines=body[:-len(eol)].split(eol)
            else:
                raw_lines=[]
            assert len(raw_lines)==n_lines
            if line_width:
                for ln in raw_lines[:-1]:
                    assert len(ln)==line_width
                if raw_lines:
                    assert 0<len(raw_lines[-1])<=line_width
            stream=b"".join(raw_lines)
            assert len(stream)==encoded_total
            s=stream.decode()
            if fmt=="space":
                parts=s.split(" ") if s else []
                assert parts==group_strs
                s="".join(parts)
            assert len(s)==len(enc_plain)
            assert all(c in alphabet for c in s)
            lead=0
            for c in s:
                if c==alphabet[0]: lead+=1
                else: break
            assert lead==leading_zero_bytes
            val=0
            for c in s[lead:]:
                val=val*58+alphabet.index(c)
            sig_bytes=(val.to_bytes((val.bit_length()+7)//8,"big")
                       if val else b"")
            dec_enc=b"\x00"*lead+sig_bytes
            assert dec_enc==raw_for_enc
            if fmt=="check":
                assert len(dec_enc)>=4
                dec_data=dec_enc[:-4]
                assert dec_enc[-4:]==hashlib.sha256(
                    hashlib.sha256(dec_data).digest()).digest()[:4]
            else:
                dec_data=dec_enc
            assert dec_data==raw_data
            assert len(dec_data)==data_bytes
        except Exception:
            dec_ok=False
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec_ok and dec==tokens and
                        len(packed)==(N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[0,1,N,N,N,0,0,total_bytes-data_bytes,
                        data_bytes,0,N,0,0,N,0]]
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=0,
                    short_total=byte_pad_bits,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=1,block_size=4096,
                    block_sizes=[N],block_starts=[0],
                    block_headers=[total_bytes-data_bytes],
                    n_chunks=n_lines,chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([byte_pad_bits],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([total_bytes-data_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=total_bytes-data_bytes,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,padding=byte_pad_bits,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=0,end_bytes=0,record_pad=0,
                    total_bytes=total_bytes,chksum=padding_chars)
    def _base62_encode(tokens,fmt="primary",
                   container_excluded=False,
                   header_footer_excluded=False,
                   padding_excluded=False,
                   crlfs_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
            raw_data=bytes(index[t]&255 for t in tokens)
        elif data_mode=="utf8":
            raw_data=b"".join(t.encode()+b"\n" for t in tokens)
            data_bytes=len(raw_data); data_bits=8*data_bytes
            dict_bytes=0
        elif data_mode=="dict":
            dict_raw=b"".join(a.encode()+b"\n" for a in alpha)
            dict_bytes=len(dict_raw)
            raw_data=dict_raw+bytes(packed)
            data_bytes=len(raw_data); data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0; raw_data=bytes(packed)
        byte_pad_bits=data_bytes*8-data_bits
        line_width=64; label="IDENTIFIERS"
        alphabet=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
                  "abcdefghijklmnopqrstuvwxyz")
        if fmt=="line56": line_width=56
        elif fmt=="line40": line_width=40
        elif fmt=="nowrap": line_width=0
        elif fmt=="longlabel": label="IDENTIFIERS DATA"
        elif fmt=="alt1":
            alphabet=("ABCDEFGHIJKLMNOPQRSTUVWXYZ"
                      "abcdefghijklmnopqrstuvwxyz0123456789")
        elif fmt=="alt2":
            alphabet=("abcdefghijklmnopqrstuvwxyz"
                      "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789")
        assert len(alphabet)==62 and len(set(alphabet))==62
        eol=b"\n" if fmt=="lf" else b"\r\n"
        header_line=("-----BEGIN %s-----"%label).encode()+eol
        footer_line=("-----END %s-----"%label).encode()+eol
        header_eol=len(eol); footer_eol=len(eol)
        # Base62: leading 0x00 bytes -> leading alphabet[0]
        # chars; rest one big-endian integer, MSD first.
        # fmt check: labelled 4-byte double-SHA256
        # checksum appended to data before encoding (labelled).
        raw_for_enc=raw_data
        checksum_bytes=0
        if fmt=="check":
            raw_for_enc=raw_data+hashlib.sha256(
                hashlib.sha256(raw_data).digest()).digest()[:4]
            checksum_bytes=4
        leading_zero_bytes=0
        for b in raw_for_enc:
            if b==0: leading_zero_bytes+=1
            else: break
        val=int.from_bytes(raw_for_enc,"big") if raw_for_enc else 0
        digs=[]
        while val>0:
            val,rem62=divmod(val,62); digs.append(alphabet[rem62])
        significant="".join(reversed(digs))
        enc_plain=alphabet[0]*leading_zero_bytes+significant
        group_strs=[enc_plain[i:i+8]
                    for i in range(0,len(enc_plain),8)]
        if fmt=="space": enc=" ".join(group_strs)
        else: enc=enc_plain
        encoded=enc.encode()
        encoded_total=len(encoded)
        groups=len(group_strs)
        padding_chars=leading_zero_bytes
        encoded_data_chars=len(significant)
        if encoded_total==0:
            n_lines=0
        elif line_width==0:
            n_lines=1
        else:
            n_lines=(encoded_total+line_width-1)//line_width
        if line_width==0:
            enc_lines=encoded+eol if encoded else b""
        else:
            enc_lines=b"".join(
                encoded[i:i+line_width]+eol
                for i in range(0,encoded_total,line_width))
        if fmt=="no-header-footer":
            text=enc_lines
        else:
            text=header_line+enc_lines+footer_line
        total_bytes=len(text)
        if header_footer_excluded:
            total_bytes-=(len(header_line)+len(footer_line))
        if crlfs_excluded:
            total_bytes-=(len(eol)*n_lines+header_eol+footer_eol)
        B=8*total_bytes
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        payload=data_bits; header=B-payload
        control_total=B-8*data_bytes
        if container_excluded: control_total=0
        split=[len(header_line)-header_eol,header_eol,
               encoded_data_chars,padding_chars,encoded_total,
               line_width,n_lines*len(eol),
               len(footer_line)-footer_eol,footer_eol,
               len(text),n_lines,data_bytes,data_bits,
               byte_pad_bits,62,groups]
        header_fields=[line_width,label,len(header_line),
                       len(footer_line),encoded_total,
                       padding_chars,n_lines,data_bytes,
                       len(text),alphabet,groups,byte_pad_bits]
        container_bytes=[split,header_fields,data_bytes,
                         total_bytes,n_lines,encoded_total,
                         padding_chars,byte_pad_bits,data_bits,
                         1,[len(header_line),
                            encoded_total+n_lines*len(eol),
                            len(footer_line)],
                         [line_width,label,data_bytes],label,leading_zero_bytes,
                         dict_bytes,1,0,[data_bytes],0,0,
                         "base62"]
        dec_ok=True
        try:
            body=text
            if fmt!="no-header-footer":
                assert body.startswith(header_line)
                body=body[len(header_line):]
                assert body.endswith(footer_line)
                body=body[:-len(footer_line)]
            if body:
                assert body.endswith(eol)
                raw_lines=body[:-len(eol)].split(eol)
            else:
                raw_lines=[]
            assert len(raw_lines)==n_lines
            if line_width:
                for ln in raw_lines[:-1]:
                    assert len(ln)==line_width
                if raw_lines:
                    assert 0<len(raw_lines[-1])<=line_width
            stream=b"".join(raw_lines)
            assert len(stream)==encoded_total
            s=stream.decode()
            if fmt=="space":
                parts=s.split(" ") if s else []
                assert parts==group_strs
                s="".join(parts)
            assert len(s)==len(enc_plain)
            assert all(c in alphabet for c in s)
            lead=0
            for c in s:
                if c==alphabet[0]: lead+=1
                else: break
            assert lead==leading_zero_bytes
            val=0
            for c in s[lead:]:
                val=val*62+alphabet.index(c)
            sig_bytes=(val.to_bytes((val.bit_length()+7)//8,"big")
                       if val else b"")
            dec_enc=b"\x00"*lead+sig_bytes
            assert dec_enc==raw_for_enc
            if fmt=="check":
                assert len(dec_enc)>=4
                dec_data=dec_enc[:-4]
                assert dec_enc[-4:]==hashlib.sha256(
                    hashlib.sha256(dec_data).digest()).digest()[:4]
            else:
                dec_data=dec_enc
            assert dec_data==raw_data
            assert len(dec_data)==data_bytes
        except Exception:
            dec_ok=False
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec_ok and dec==tokens and
                        len(packed)==(N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[0,1,N,N,N,0,0,total_bytes-data_bytes,
                        data_bytes,0,N,0,0,N,0]]
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=0,
                    short_total=byte_pad_bits,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=1,block_size=4096,
                    block_sizes=[N],block_starts=[0],
                    block_headers=[total_bytes-data_bytes],
                    n_chunks=n_lines,chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([byte_pad_bits],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([total_bytes-data_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=total_bytes-data_bytes,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,padding=byte_pad_bits,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=0,end_bytes=0,record_pad=0,
                    total_bytes=total_bytes,chksum=padding_chars)
    def _base45_encode(tokens,fmt="primary",
                   container_excluded=False,
                   header_footer_excluded=False,
                   padding_excluded=False,
                   crlfs_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
            raw_data=bytes(index[t]&255 for t in tokens)
        elif data_mode=="utf8":
            raw_data=b"".join(t.encode()+b"\n" for t in tokens)
            data_bytes=len(raw_data); data_bits=8*data_bytes
            dict_bytes=0
        elif data_mode=="dict":
            dict_raw=b"".join(a.encode()+b"\n" for a in alpha)
            dict_bytes=len(dict_raw)
            raw_data=dict_raw+bytes(packed)
            data_bytes=len(raw_data); data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0; raw_data=bytes(packed)
        byte_pad_bits=data_bytes*8-data_bits
        line_width=64; label="IDENTIFIERS"
        alphabet=("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"
                  " $%*+-./:")
        if fmt=="line56": line_width=56
        elif fmt=="line40": line_width=40
        elif fmt=="nowrap": line_width=0
        elif fmt=="longlabel": label="IDENTIFIERS DATA"
        assert len(alphabet)==45 and len(set(alphabet))==45
        assert alphabet[36]==" "
        eol=b"\n" if fmt=="lf" else b"\r\n"
        header_line=("-----BEGIN %s-----"%label).encode()+eol
        footer_line=("-----END %s-----"%label).encode()+eol
        header_eol=len(eol); footer_eol=len(eol)
        # Base45 (RFC 9285): byte pairs -> 3 chars LSB first;
        # final single byte -> 2 chars. fmt msb = labelled
        # non-RFC most-significant-first within each group.
        raw_for_enc=raw_data
        checksum_bytes=0
        if fmt=="check":
            raw_for_enc=raw_data+hashlib.sha256(
                hashlib.sha256(raw_data).digest()).digest()[:4]
            checksum_bytes=4
        pair_count=len(raw_for_enc)//2
        single_count=len(raw_for_enc)%2
        chars=[]
        for i in range(0,len(raw_for_enc)-1,2):
            v=raw_for_enc[i]*256+raw_for_enc[i+1]
            trip=[alphabet[v%45],alphabet[(v//45)%45],
                  alphabet[v//2025]]
            if fmt=="msb": trip=list(reversed(trip))
            chars.extend(trip)
        if single_count:
            bv=raw_for_enc[-1]
            pair=[alphabet[bv%45],alphabet[bv//45]]
            if fmt=="msb": pair=list(reversed(pair))
            chars.extend(pair)
        enc_plain="".join(chars)
        space_chars=enc_plain.count(" ")
        group_strs=[enc_plain[i:i+8]
                    for i in range(0,len(enc_plain),8)]
        if fmt=="space": enc=" ".join(group_strs)
        else: enc=enc_plain
        encoded=enc.encode()
        encoded_total=len(encoded)
        groups=len(group_strs)
        padding_chars=single_count*2
        encoded_data_chars=pair_count*3
        if encoded_total==0:
            n_lines=0
        elif line_width==0:
            n_lines=1
        else:
            n_lines=(encoded_total+line_width-1)//line_width
        if line_width==0:
            enc_lines=encoded+eol if encoded else b""
        else:
            enc_lines=b"".join(
                encoded[i:i+line_width]+eol
                for i in range(0,encoded_total,line_width))
        if fmt=="no-header-footer":
            text=enc_lines
        else:
            text=header_line+enc_lines+footer_line
        total_bytes=len(text)
        if header_footer_excluded:
            total_bytes-=(len(header_line)+len(footer_line))
        if crlfs_excluded:
            total_bytes-=(len(eol)*n_lines+header_eol+footer_eol)
        B=8*total_bytes
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        payload=data_bits; header=B-payload
        control_total=B-8*data_bytes
        if container_excluded: control_total=0
        split=[len(header_line)-header_eol,header_eol,
               encoded_data_chars,padding_chars,encoded_total,
               line_width,n_lines*len(eol),
               len(footer_line)-footer_eol,footer_eol,
               len(text),n_lines,data_bytes,data_bits,
               byte_pad_bits,45,groups]
        header_fields=[line_width,label,len(header_line),
                       len(footer_line),encoded_total,
                       padding_chars,n_lines,data_bytes,
                       len(text),alphabet,groups,byte_pad_bits,
                       pair_count,single_count,space_chars]
        container_bytes=[split,header_fields,data_bytes,
                         total_bytes,n_lines,encoded_total,
                         padding_chars,byte_pad_bits,data_bits,
                         1,[len(header_line),
                            encoded_total+n_lines*len(eol),
                            len(footer_line)],
                         [line_width,label,data_bytes],label,space_chars,
                         dict_bytes,1,0,[data_bytes],0,0,
                         "base45"]
        dec_ok=True
        try:
            body=text
            if fmt!="no-header-footer":
                assert body.startswith(header_line)
                body=body[len(header_line):]
                assert body.endswith(footer_line)
                body=body[:-len(footer_line)]
            if body:
                assert body.endswith(eol)
                raw_lines=body[:-len(eol)].split(eol)
            else:
                raw_lines=[]
            assert len(raw_lines)==n_lines
            if line_width:
                for ln in raw_lines[:-1]:
                    assert len(ln)==line_width
                if raw_lines:
                    assert 0<len(raw_lines[-1])<=line_width
            stream=b"".join(raw_lines)
            assert len(stream)==encoded_total
            s=stream.decode()
            if fmt=="space":
                # labelled ambiguity: alphabet contains space;
                # parse 8-char groups + separator positionally.
                parts=[]; pos=0
                while pos<len(s):
                    parts.append(s[pos:pos+8]); pos+=8
                    if pos<len(s):
                        assert s[pos]==" "; pos+=1
                assert parts==group_strs
                s="".join(parts)
            assert len(s)==len(enc_plain)
            assert all(c in alphabet for c in s)
            assert s.count(" ")==space_chars
            dec_enc=bytearray(); i=0
            while i+3<=len(s):
                g=s[i:i+3]
                if fmt=="msb": g=g[::-1]
                v=(alphabet.index(g[0])+45*alphabet.index(g[1])
                   +2025*alphabet.index(g[2]))
                assert v<=65535
                dec_enc.extend([v//256,v%256]); i+=3
            if i<len(s):
                g=s[i:]
                assert len(g)==2
                if fmt=="msb": g=g[::-1]
                v=alphabet.index(g[0])+45*alphabet.index(g[1])
                assert v<=255
                dec_enc.append(v)
            dec_enc=bytes(dec_enc)
            assert dec_enc==raw_for_enc
            if fmt=="check":
                assert len(dec_enc)>=4
                dec_data=dec_enc[:-4]
                assert dec_enc[-4:]==hashlib.sha256(
                    hashlib.sha256(dec_data).digest()).digest()[:4]
            else:
                dec_data=dec_enc
            assert dec_data==raw_data
            assert len(dec_data)==data_bytes
        except Exception:
            dec_ok=False
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec_ok and dec==tokens and
                        len(packed)==(N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[0,1,N,N,N,0,0,total_bytes-data_bytes,
                        data_bytes,0,N,0,0,N,0]]
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=0,
                    short_total=byte_pad_bits,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=1,block_size=4096,
                    block_sizes=[N],block_starts=[0],
                    block_headers=[total_bytes-data_bytes],
                    n_chunks=n_lines,chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([byte_pad_bits],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([total_bytes-data_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=total_bytes-data_bytes,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,padding=byte_pad_bits,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=0,end_bytes=0,record_pad=0,
                    total_bytes=total_bytes,chksum=space_chars)
    def _z85_encode(tokens,fmt="primary",
                   container_excluded=False,
                   header_footer_excluded=False,
                   padding_excluded=False,
                   crlfs_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
            raw_data=bytes(index[t]&255 for t in tokens)
        elif data_mode=="utf8":
            raw_data=b"".join(t.encode()+b"\n" for t in tokens)
            data_bytes=len(raw_data); data_bits=8*data_bytes
            dict_bytes=0
        elif data_mode=="dict":
            dict_raw=b"".join(a.encode()+b"\n" for a in alpha)
            dict_bytes=len(dict_raw)
            raw_data=dict_raw+bytes(packed)
            data_bytes=len(raw_data); data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0; raw_data=bytes(packed)
        byte_pad_bits=data_bytes*8-data_bits
        line_width=64; label="IDENTIFIERS"
        alphabet=("0123456789abcdefghijklmnopqrstuvwxyz"
                  "ABCDEFGHIJKLMNOPQRSTUVWXYZ.-:+=^!/*?&<>()[]{}@%$#")
        if fmt=="line56": line_width=56
        elif fmt=="line40": line_width=40
        elif fmt=="nowrap": line_width=0
        elif fmt=="longlabel": label="IDENTIFIERS DATA"
        assert len(alphabet)==85 and len(set(alphabet))==85
        eol=b"\n" if fmt=="lf" else b"\r\n"
        header_line=("-----BEGIN %s-----"%label).encode()+eol
        footer_line=("-----END %s-----"%label).encode()+eol
        header_eol=len(eol); footer_eol=len(eol)
        # Z85 (ZeroMQ): data zero-padded to multiple of 4,
        # each 4-byte big-endian uint32 -> 5 chars MSB first
        # by division 85^4..85^0. fmt little = labelled
        # non-canonical little-endian uint32; fmt revchars =
        # labelled reversed char order within each group.
        raw_for_enc=raw_data
        checksum_bytes=0
        if fmt=="check":
            raw_for_enc=raw_data+hashlib.sha256(
                hashlib.sha256(raw_data).digest()).digest()[:4]
            checksum_bytes=4
        z85_pad_bytes=(-len(raw_for_enc))%4 if raw_for_enc else 0
        padded=raw_for_enc+b"\x00"*z85_pad_bytes
        group_count=len(padded)//4
        chars=[]
        for i in range(0,len(padded),4):
            g=padded[i:i+4]
            v=int.from_bytes(g,"little" if fmt=="little" else "big")
            grp=[]
            for p in (85**4,85**3,85**2,85,1):
                grp.append(alphabet[v//p]); v%=p
            if fmt=="revchars": grp=list(reversed(grp))
            chars.extend(grp)
        enc_plain="".join(chars)
        space_chars=z85_pad_bytes
        group_strs=[enc_plain[i:i+8]
                    for i in range(0,len(enc_plain),8)]
        if fmt=="space": enc=" ".join(group_strs)
        else: enc=enc_plain
        encoded=enc.encode()
        encoded_total=len(encoded)
        groups=len(group_strs)
        padding_chars=z85_pad_bytes
        encoded_data_chars=group_count*5
        if encoded_total==0:
            n_lines=0
        elif line_width==0:
            n_lines=1
        else:
            n_lines=(encoded_total+line_width-1)//line_width
        if line_width==0:
            enc_lines=encoded+eol if encoded else b""
        else:
            enc_lines=b"".join(
                encoded[i:i+line_width]+eol
                for i in range(0,encoded_total,line_width))
        if fmt=="no-header-footer":
            text=enc_lines
        else:
            text=header_line+enc_lines+footer_line
        total_bytes=len(text)
        if header_footer_excluded:
            total_bytes-=(len(header_line)+len(footer_line))
        if crlfs_excluded:
            total_bytes-=(len(eol)*n_lines+header_eol+footer_eol)
        B=8*total_bytes
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        payload=data_bits; header=B-payload
        control_total=B-8*data_bytes
        if container_excluded: control_total=0
        split=[len(header_line)-header_eol,header_eol,
               encoded_data_chars,padding_chars,encoded_total,
               line_width,n_lines*len(eol),
               len(footer_line)-footer_eol,footer_eol,
               len(text),n_lines,data_bytes,data_bits,
               byte_pad_bits,85,groups]
        header_fields=[line_width,label,len(header_line),
                       len(footer_line),encoded_total,
                       padding_chars,n_lines,data_bytes,
                       len(text),alphabet,groups,byte_pad_bits,
                       group_count,z85_pad_bytes,space_chars]
        container_bytes=[split,header_fields,data_bytes,
                         total_bytes,n_lines,encoded_total,
                         padding_chars,byte_pad_bits,data_bits,
                         1,[len(header_line),
                            encoded_total+n_lines*len(eol),
                            len(footer_line)],
                         [line_width,label,data_bytes],label,space_chars,
                         dict_bytes,1,0,[data_bytes],0,0,
                         "z85"]
        dec_ok=True
        try:
            body=text
            if fmt!="no-header-footer":
                assert body.startswith(header_line)
                body=body[len(header_line):]
                assert body.endswith(footer_line)
                body=body[:-len(footer_line)]
            if body:
                assert body.endswith(eol)
                raw_lines=body[:-len(eol)].split(eol)
            else:
                raw_lines=[]
            assert len(raw_lines)==n_lines
            if line_width:
                for ln in raw_lines[:-1]:
                    assert len(ln)==line_width
                if raw_lines:
                    assert 0<len(raw_lines[-1])<=line_width
            stream=b"".join(raw_lines)
            assert len(stream)==encoded_total
            s=stream.decode()
            if fmt=="space":
                # labelled ambiguity: alphabet contains space;
                # parse 8-char groups + separator positionally.
                parts=[]; pos=0
                while pos<len(s):
                    parts.append(s[pos:pos+8]); pos+=8
                    if pos<len(s):
                        assert s[pos]==" "; pos+=1
                assert parts==group_strs
                s="".join(parts)
            assert len(s)==len(enc_plain)
            assert len(s)%5==0
            assert all(c in alphabet for c in s)
            dec_padded=bytearray()
            for i in range(0,len(s),5):
                g=s[i:i+5]
                if fmt=="revchars": g=g[::-1]
                v=0
                for c in g: v=v*85+alphabet.index(c)
                assert v<=4294967295
                dec_padded.extend(v.to_bytes(4,"little" if fmt=="little" else "big"))
            assert bytes(dec_padded)==padded
            dec_enc=bytes(dec_padded[:len(dec_padded)-z85_pad_bytes]) if z85_pad_bytes else bytes(dec_padded)
            assert dec_enc==raw_for_enc
            if fmt=="check":
                assert len(dec_enc)>=4
                dec_data=dec_enc[:-4]
                assert dec_enc[-4:]==hashlib.sha256(
                    hashlib.sha256(dec_data).digest()).digest()[:4]
            else:
                dec_data=dec_enc
            assert dec_data==raw_data
            assert len(dec_data)==data_bytes
        except Exception:
            dec_ok=False
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec_ok and dec==tokens and
                        len(packed)==(N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[0,1,N,N,N,0,0,total_bytes-data_bytes,
                        data_bytes,0,N,0,0,N,0]]
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=0,
                    short_total=byte_pad_bits,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=1,block_size=4096,
                    block_sizes=[N],block_starts=[0],
                    block_headers=[total_bytes-data_bytes],
                    n_chunks=n_lines,chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([byte_pad_bits],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([total_bytes-data_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=total_bytes-data_bytes,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,padding=byte_pad_bits,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=0,end_bytes=0,record_pad=0,
                    total_bytes=total_bytes,chksum=z85_pad_bytes)
    def _base91_encode(tokens,fmt="primary",
                   container_excluded=False,
                   header_footer_excluded=False,
                   padding_excluded=False,
                   crlfs_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
            raw_data=bytes(index[t]&255 for t in tokens)
        elif data_mode=="utf8":
            raw_data=b"".join(t.encode()+b"\n" for t in tokens)
            data_bytes=len(raw_data); data_bits=8*data_bytes
            dict_bytes=0
        elif data_mode=="dict":
            dict_raw=b"".join(a.encode()+b"\n" for a in alpha)
            dict_bytes=len(dict_raw)
            raw_data=dict_raw+bytes(packed)
            data_bytes=len(raw_data); data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0; raw_data=bytes(packed)
        byte_pad_bits=data_bytes*8-data_bits
        line_width=64; label="IDENTIFIERS"
        alphabet=('ABCDEFGHIJKLMNOPQRSTUVWXYZ'
                  'abcdefghijklmnopqrstuvwxyz0123456789'
                  '!#$%&()*+,./:;<=>?@[]^_`{|}~"')
        assert len(alphabet)==91 and len(set(alphabet))==91
        if fmt=="line56": line_width=56
        elif fmt=="line40": line_width=40
        elif fmt=="nowrap": line_width=0
        elif fmt=="longlabel": label="IDENTIFIERS DATA"
        elif fmt=="revalpha": alphabet=alphabet[::-1]
        eol=b"\n" if fmt=="lf" else b"\r\n"
        header_line=("-----BEGIN %s-----"%label).encode()+eol
        footer_line=("-----END %s-----"%label).encode()+eol
        header_eol=len(eol); footer_eol=len(eol)
        # basE91 canonical bit-queue: b|=byte<<n, n+=8;
        # if n>13: v=b&8191, 13 bits if v>88 else 14 bits,
        # emit alphabet[v%91], alphabet[v//91]. Final flush
        # if n>0: alphabet[b%91] plus alphabet[b//91] iff
        # n>7 or b>90.
        raw_for_enc=raw_data
        checksum_bytes=0
        if fmt=="check":
            raw_for_enc=raw_data+hashlib.sha256(
                hashlib.sha256(raw_data).digest()).digest()[:4]
            checksum_bytes=4
        def _enc91(data,alpha91):
            b=0; n=0; out=[]; c13=0; c14=0
            for byte in data:
                b|=byte<<n; n+=8
                if n>13:
                    v=b&8191
                    if v>88:
                        b>>=13; n-=13; c13+=1
                    else:
                        v=b&16383; b>>=14; n-=14; c14+=1
                    out.append(alpha91[v%91])
                    out.append(alpha91[v//91])
            final_n=n; final_b=b; flush=0
            if n>0:
                out.append(alpha91[b%91]); flush=1
                if n>7 or b>90:
                    out.append(alpha91[b//91]); flush=2
            return "".join(out),c13,c14,final_n,final_b,flush
        enc_plain,chunk13,chunk14,final_n,final_b,final_flush=_enc91(raw_for_enc,alphabet)
        pair_count=chunk13+chunk14
        if fmt=="pairswap":
            swapped=[]
            for i in range(0,len(enc_plain)-1,2):
                swapped.append(enc_plain[i+1]); swapped.append(enc_plain[i])
            if len(enc_plain)%2: swapped.append(enc_plain[-1])
            enc_plain="".join(swapped)
        space_chars=final_flush
        group_strs=[enc_plain[i:i+8]
                    for i in range(0,len(enc_plain),8)]
        if fmt=="space": enc=" ".join(group_strs)
        else: enc=enc_plain
        encoded=enc.encode()
        encoded_total=len(encoded)
        groups=len(group_strs)
        padding_chars=final_flush
        encoded_data_chars=len(enc_plain)
        if encoded_total==0:
            n_lines=0
        elif line_width==0:
            n_lines=1
        else:
            n_lines=(encoded_total+line_width-1)//line_width
        if line_width==0:
            enc_lines=encoded+eol if encoded else b""
        else:
            enc_lines=b"".join(
                encoded[i:i+line_width]+eol
                for i in range(0,encoded_total,line_width))
        if fmt=="no-header-footer":
            text=enc_lines
        else:
            text=header_line+enc_lines+footer_line
        total_bytes=len(text)
        if header_footer_excluded:
            total_bytes-=(len(header_line)+len(footer_line))
        if crlfs_excluded:
            total_bytes-=(len(eol)*n_lines+header_eol+footer_eol)
        B=8*total_bytes
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        payload=data_bits; header=B-payload
        control_total=B-8*data_bytes
        if container_excluded: control_total=0
        split=[len(header_line)-header_eol,header_eol,
               encoded_data_chars,padding_chars,encoded_total,
               line_width,n_lines*len(eol),
               len(footer_line)-footer_eol,footer_eol,
               len(text),n_lines,data_bytes,data_bits,
               byte_pad_bits,91,groups]
        header_fields=[line_width,label,len(header_line),
                       len(footer_line),encoded_total,
                       padding_chars,n_lines,data_bytes,
                       len(text),alphabet,groups,byte_pad_bits,
                       pair_count,chunk13,chunk14,final_n,
                       final_b,final_flush]
        container_bytes=[split,header_fields,data_bytes,
                         total_bytes,n_lines,encoded_total,
                         padding_chars,byte_pad_bits,data_bits,
                         1,[len(header_line),
                            encoded_total+n_lines*len(eol),
                            len(footer_line)],
                         [line_width,label,data_bytes],label,space_chars,
                         dict_bytes,1,0,[data_bytes],0,0,
                         "base91"]
        dec_ok=True
        try:
            body=text
            if fmt!="no-header-footer":
                assert body.startswith(header_line)
                body=body[len(header_line):]
                assert body.endswith(footer_line)
                body=body[:-len(footer_line)]
            if body:
                assert body.endswith(eol)
                raw_lines=body[:-len(eol)].split(eol)
            else:
                raw_lines=[]
            assert len(raw_lines)==n_lines
            if line_width:
                for ln in raw_lines[:-1]:
                    assert len(ln)==line_width
                if raw_lines:
                    assert 0<len(raw_lines[-1])<=line_width
            stream=b"".join(raw_lines)
            assert len(stream)==encoded_total
            s=stream.decode()
            if fmt=="space":
                parts=[]; pos=0
                while pos<len(s):
                    parts.append(s[pos:pos+8]); pos+=8
                    if pos<len(s):
                        assert s[pos]==" "; pos+=1
                assert parts==group_strs
                s="".join(parts)
            if fmt=="pairswap":
                un=[]
                for i in range(0,len(s)-1,2):
                    un.append(s[i+1]); un.append(s[i])
                if len(s)%2: un.append(s[-1])
                s="".join(un)
            assert all(c in alphabet for c in s)
            # basE91 decode: pairs v=c0+91*c1
            dec=bytearray(); b=0; n=0; v=-1
            for c in s:
                cv=alphabet.index(c)
                if v<0:
                    v=cv
                else:
                    v+=cv*91; b|=v<<n
                    n+=13 if (v&8191)>88 else 14
                    while n>7:
                        dec.append(b&255); b>>=8; n-=8
                    v=-1
            if v>=0:
                # final single char: emit one byte iff n>0
                if n>0:
                    dec.append((b|(v<<n))&255)
            dec_enc=bytes(dec)
            assert dec_enc==raw_for_enc
            # canonical check: re-encoding reproduces chars
            re_enc,rc13,rc14,rfn,rfb,rflush=_enc91(dec_enc,alphabet)
            assert re_enc==s
            assert (rc13,rc14,rfn,rfb,rflush)==(chunk13,chunk14,final_n,final_b,final_flush)
            if fmt=="check":
                assert len(dec_enc)>=4
                dec_data=dec_enc[:-4]
                assert dec_enc[-4:]==hashlib.sha256(
                    hashlib.sha256(dec_data).digest()).digest()[:4]
            else:
                dec_data=dec_enc
            assert dec_data==raw_data
            assert len(dec_data)==data_bytes
        except Exception:
            dec_ok=False
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec_ok and dec==tokens and
                        len(packed)==(N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[0,1,N,N,N,0,0,total_bytes-data_bytes,
                        data_bytes,0,N,0,0,N,0]]
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=0,
                    short_total=byte_pad_bits,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=1,block_size=4096,
                    block_sizes=[N],block_starts=[0],
                    block_headers=[total_bytes-data_bytes],
                    n_chunks=n_lines,chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([byte_pad_bits],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([total_bytes-data_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=total_bytes-data_bytes,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,padding=byte_pad_bits,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=0,end_bytes=0,record_pad=0,
                    total_bytes=total_bytes,chksum=final_flush)
    def _qp_encode(tokens,fmt="primary",
                   container_excluded=False,
                   header_footer_excluded=False,
                   padding_excluded=False,
                   crlfs_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
            raw_data=bytes(index[t]&255 for t in tokens)
        elif data_mode=="utf8":
            raw_data=b"".join(t.encode()+b"\n" for t in tokens)
            data_bytes=len(raw_data); data_bits=8*data_bytes
            dict_bytes=0
        elif data_mode=="dict":
            dict_raw=b"".join(a.encode()+b"\n" for a in alpha)
            dict_bytes=len(dict_raw)
            raw_data=dict_raw+bytes(packed)
            data_bytes=len(raw_data); data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0; raw_data=bytes(packed)
        byte_pad_bits=data_bytes*8-data_bits
        content_limit=75; label="IDENTIFIERS"
        if fmt=="line72": content_limit=71
        elif fmt=="line64": content_limit=63
        elif fmt=="nowrap": content_limit=0
        elif fmt=="longlabel": label="IDENTIFIERS DATA"
        eol=b"\n" if fmt=="lf" else b"\r\n"
        header_line=("-----BEGIN %s-----"%label).encode()+eol
        footer_line=("-----END %s-----"%label).encode()+eol
        header_eol=len(eol); footer_eol=len(eol)
        raw_for_enc=raw_data
        checksum_bytes=0
        if fmt=="check":
            raw_for_enc=raw_data+hashlib.sha256(
                hashlib.sha256(raw_data).digest()).digest()[:4]
            checksum_bytes=4
        # RFC 2045 quoted-printable, pinned rendering:
        # literal printable 33-60 and 62-126 (so "="=61 is
        # always escaped); space/tab literal only when not
        # at end of a physical line -- a space/tab token
        # that would end a line (next token wraps) or end
        # the data is escaped =20/=09, iterated to a fixed
        # point because escaping lengthens the token and
        # can move later tokens across a break; every
        # other byte =XX uppercase hex (lowercase only in
        # the labelled lowerhex variant). Soft breaks
        # "=" + CRLF: greedy break before a token that
        # would exceed 75 chars of content, so no physical
        # line exceeds 76 chars incl. the soft-break "=";
        # final line CRLF; no trailing whitespace.
        def _qp_body(data):
            hexfmt="=%02x" if fmt=="lowerhex" else "=%02X"
            toks=[]
            for byte in data:
                if byte in (32,9):
                    if fmt=="escws":
                        toks.append([byte,(hexfmt%byte).encode(),
                                     "escws"])
                    else:
                        toks.append([byte,bytes([byte]),"litws"])
                elif fmt=="escdotdash" and byte in (46,45):
                    toks.append([byte,(hexfmt%byte).encode(),"esc"])
                elif 33<=byte<=60 or 62<=byte<=126:
                    toks.append([byte,bytes([byte]),"lit"])
                else:
                    toks.append([byte,(hexfmt%byte).encode(),"esc"])
            while True:
                lines=[]; cur=[]; curlen=0
                for tk in toks:
                    if (content_limit and cur and
                            curlen+len(tk[1])>content_limit):
                        lines.append(cur); cur=[]; curlen=0
                    cur.append(tk); curlen+=len(tk[1])
                if cur: lines.append(cur)
                changed=False
                for ln in lines:
                    if ln and ln[-1][2]=="litws":
                        b0=ln[-1][0]
                        ln[-1][1]=(hexfmt%b0).encode()
                        ln[-1][2]="escws"; changed=True
                if not changed:
                    break
            contents=[b"".join(tk[1] for tk in ln)
                      for ln in lines]
            if contents:
                body=b""
                for i,c in enumerate(contents):
                    if i<len(contents)-1:
                        body+=c+b"="+eol
                    else:
                        body+=c+eol
            else:
                body=b""
            stats=dict(
                literal_chars=sum(1 for tk in toks
                                  if tk[2]=="lit"),
                escaped_triplets=sum(1 for tk in toks
                                     if tk[2] in ("esc","escws")),
                litws=sum(1 for tk in toks if tk[2]=="litws"),
                escws=sum(1 for tk in toks if tk[2]=="escws"),
                content_chars=sum(len(c) for c in contents),
                n_lines=len(contents),
                soft_breaks=max(0,len(contents)-1),
                line_lengths=[len(c)+(1 if i<len(contents)-1
                                      else 0)
                              for i,c in enumerate(contents)],
                contents=contents)
            return body,stats
        body,qs=_qp_body(raw_for_enc)
        literal_chars=qs["literal_chars"]
        escaped_triplets=qs["escaped_triplets"]
        litws=qs["litws"]; escws=qs["escws"]
        content_chars=qs["content_chars"]
        n_lines=qs["n_lines"]; soft_breaks=qs["soft_breaks"]
        line_lengths=qs["line_lengths"]
        max_line=max(line_lengths) if line_lengths else 0
        mean_line=(r(sum(line_lengths)/len(line_lengths))
                   if line_lengths else 0.0)
        body_ending_bytes=(soft_breaks*(1+len(eol))+
                           (len(eol) if n_lines else 0))
        encoded_total=content_chars
        groups=len(raw_for_enc)
        padding_chars=escaped_triplets
        if fmt=="no-header-footer":
            text=body
        else:
            text=header_line+body+footer_line
        total_bytes=len(text)
        if header_footer_excluded:
            total_bytes-=(len(header_line)+len(footer_line))
        if crlfs_excluded:
            total_bytes-=(body_ending_bytes-
                          soft_breaks+header_eol+footer_eol)
        B=8*total_bytes
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        payload=data_bits; header=B-payload
        control_total=B-8*data_bytes
        if container_excluded: control_total=0
        split=[len(header_line)-header_eol,header_eol,
               literal_chars,escaped_triplets,content_chars,
               content_limit,body_ending_bytes,
               len(footer_line)-footer_eol,footer_eol,
               len(text),n_lines,data_bytes,data_bits,
               byte_pad_bits,soft_breaks,groups]
        header_fields=[content_limit,label,len(header_line),
                       len(footer_line),content_chars,
                       escaped_triplets,n_lines,data_bytes,
                       len(text),literal_chars,litws,escws,
                       soft_breaks,max_line,mean_line,
                       (len(eol) if n_lines else 0),
                       checksum_bytes,line_lengths]
        container_bytes=[split,header_fields,data_bytes,
                         total_bytes,n_lines,content_chars,
                         escaped_triplets,byte_pad_bits,data_bits,
                         1,[len(header_line),len(body),
                            len(footer_line)],
                         [content_limit,label,data_bytes],label,
                         litws,dict_bytes,1,0,[data_bytes],0,0,
                         "quoted-printable"]
        dec_ok=True
        try:
            btext=text
            if fmt!="no-header-footer":
                assert btext.startswith(header_line)
                btext=btext[len(header_line):]
                assert btext.endswith(footer_line)
                btext=btext[:-len(footer_line)]
            assert btext==body
            if btext:
                assert btext.endswith(eol)
                raw_lines=btext[:-len(eol)].split(eol)
            else:
                raw_lines=[]
            assert len(raw_lines)==n_lines
            for i,ln in enumerate(raw_lines):
                assert not ln.endswith(b" ")
                assert not ln.endswith(b"\t")
                if content_limit:
                    assert len(ln)<=content_limit+1
                if i<len(raw_lines)-1:
                    assert ln.endswith(b"=")
                    assert len(ln)-1<=content_limit
                else:
                    assert not ln.endswith(b"=")
            joined=b"".join(
                ln[:-1] if i<len(raw_lines)-1 else ln
                for i,ln in enumerate(raw_lines))
            assert len(joined)==content_chars
            dec=bytearray(); i=0
            hexdigits=(b"0123456789abcdef" if fmt=="lowerhex"
                       else b"0123456789ABCDEF")
            while i<len(joined):
                c=joined[i]
                if c==61:
                    assert i+2<len(joined)+1 and i+2<=len(joined)-1
                    h=joined[i+1:i+3]
                    assert len(h)==2
                    assert h[0] in hexdigits and h[1] in hexdigits
                    dec.append(int(h.decode(),16)); i+=3
                else:
                    assert (33<=c<=60 or 62<=c<=126 or
                            c in (32,9))
                    dec.append(c); i+=1
            dec_enc=bytes(dec)
            assert dec_enc==raw_for_enc
            re_body,re_qs=_qp_body(dec_enc)
            assert re_body==body
            assert re_qs["literal_chars"]==literal_chars
            assert re_qs["escaped_triplets"]==escaped_triplets
            assert (re_qs["litws"],re_qs["escws"])==(litws,escws)
            assert re_qs["soft_breaks"]==soft_breaks
            assert re_qs["line_lengths"]==line_lengths
            if fmt=="check":
                assert len(dec_enc)>=4
                dec_data=dec_enc[:-4]
                assert dec_enc[-4:]==hashlib.sha256(
                    hashlib.sha256(dec_data).digest()).digest()[:4]
            else:
                dec_data=dec_enc
            assert dec_data==raw_data
            assert len(dec_data)==data_bytes
        except Exception:
            dec_ok=False
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec_ok and dec==tokens and
                        len(packed)==(N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[0,1,N,N,N,0,0,total_bytes-data_bytes,
                        data_bytes,0,N,0,0,N,0]]
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=0,
                    short_total=byte_pad_bits,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=1,block_size=4096,
                    block_sizes=[N],block_starts=[0],
                    block_headers=[total_bytes-data_bytes],
                    n_chunks=n_lines,chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([byte_pad_bits],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([total_bytes-data_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=total_bytes-data_bytes,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,padding=byte_pad_bits,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=0,end_bytes=0,record_pad=0,
                    total_bytes=total_bytes,chksum=escaped_triplets)
    def _pct_encode(tokens,fmt="primary",
                   container_excluded=False,
                   header_footer_excluded=False,
                   padding_excluded=False,
                   crlfs_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
            raw_data=bytes(index[t]&255 for t in tokens)
        elif data_mode=="utf8":
            raw_data=b"".join(t.encode()+b"\n" for t in tokens)
            data_bytes=len(raw_data); data_bits=8*data_bytes
            dict_bytes=0
        elif data_mode=="dict":
            dict_raw=b"".join(a.encode()+b"\n" for a in alpha)
            dict_bytes=len(dict_raw)
            raw_data=dict_raw+bytes(packed)
            data_bytes=len(raw_data); data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0; raw_data=bytes(packed)
        byte_pad_bits=data_bytes*8-data_bits
        content_limit=64; label="IDENTIFIERS"
        if fmt=="line76": content_limit=76
        elif fmt=="line72": content_limit=72
        elif fmt=="nowrap": content_limit=0
        elif fmt=="longlabel": label="IDENTIFIERS DATA"
        eol=b"\n" if fmt=="lf" else b"\r\n"
        header_line=("-----BEGIN %s-----"%label).encode()+eol
        footer_line=("-----END %s-----"%label).encode()+eol
        header_eol=len(eol); footer_eol=len(eol)
        raw_for_enc=raw_data
        checksum_bytes=0
        if fmt=="check":
            raw_for_enc=raw_data+hashlib.sha256(
                hashlib.sha256(raw_data).digest()).digest()[:4]
            checksum_bytes=4
        # RFC 3986 percent-encoding, pinned rendering:
        # unreserved A-Z a-z 0-9 - . _ ~ literal, every
        # other byte % + two uppercase hex digits; body
        # wrapped greedily at token boundaries so no
        # physical line exceeds 64 chars (never split a
        # %XX triplet), lines joined CRLF, final CRLF.
        def _pct_body(data):
            hexfmt="%%%02x" if fmt=="lowerhex" else "%%%02X"
            unres=set(b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"
                      b"abcdefghijklmnopqrstuvwxyz"
                      b"0123456789-._~")
            if fmt=="esc-tilde": unres.discard(126)
            if fmt=="subdelims":
                unres|=set(b"!$&'()*+,;=")
            if fmt=="pathstyle": unres|=set(b"/:")
            toks=[]
            for byte in data:
                if fmt=="form" and byte==32:
                    toks.append([byte,b"+","plus"])
                elif byte in unres:
                    toks.append([byte,bytes([byte]),"lit"])
                else:
                    toks.append([byte,(hexfmt%byte).encode(),
                                 "esc"])
            lines=[]; cur=[]; curlen=0
            for tk in toks:
                if (content_limit and cur and
                        curlen+len(tk[1])>content_limit):
                    lines.append(cur); cur=[]; curlen=0
                cur.append(tk); curlen+=len(tk[1])
            if cur: lines.append(cur)
            contents=[b"".join(tk[1] for tk in ln)
                      for ln in lines]
            body=b"".join(c+eol for c in contents)
            stats=dict(
                literal_chars=sum(1 for tk in toks
                                  if tk[2] in ("lit","plus")),
                escaped_triplets=sum(1 for tk in toks
                                     if tk[2]=="esc"),
                litws=sum(1 for tk in toks if tk[0]==32),
                escws=sum(1 for tk in toks
                          if tk[2]=="plus"),
                content_chars=sum(len(c) for c in contents),
                n_lines=len(contents),
                soft_breaks=max(0,len(contents)-1),
                line_lengths=[len(c) for c in contents],
                contents=contents)
            return body,stats
        body,qs=_pct_body(raw_for_enc)
        literal_chars=qs["literal_chars"]
        escaped_triplets=qs["escaped_triplets"]
        litws=qs["litws"]; escws=qs["escws"]
        content_chars=qs["content_chars"]
        n_lines=qs["n_lines"]; soft_breaks=qs["soft_breaks"]
        line_lengths=qs["line_lengths"]
        max_line=max(line_lengths) if line_lengths else 0
        mean_line=(r(sum(line_lengths)/len(line_lengths))
                   if line_lengths else 0.0)
        body_ending_bytes=(n_lines*len(eol)
                           if n_lines else 0)
        encoded_total=content_chars
        groups=len(raw_for_enc)
        padding_chars=escaped_triplets
        if fmt=="no-header-footer":
            text=body
        else:
            text=header_line+body+footer_line
        total_bytes=len(text)
        if header_footer_excluded:
            total_bytes-=(len(header_line)+len(footer_line))
        if crlfs_excluded:
            total_bytes-=(body_ending_bytes+
                          header_eol+footer_eol)
        B=8*total_bytes
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        payload=data_bits; header=B-payload
        control_total=B-8*data_bytes
        if container_excluded: control_total=0
        split=[len(header_line)-header_eol,header_eol,
               literal_chars,escaped_triplets,content_chars,
               content_limit,body_ending_bytes,
               len(footer_line)-footer_eol,footer_eol,
               len(text),n_lines,data_bytes,data_bits,
               byte_pad_bits,soft_breaks,groups]
        header_fields=[content_limit,label,len(header_line),
                       len(footer_line),content_chars,
                       escaped_triplets,n_lines,data_bytes,
                       len(text),literal_chars,litws,escws,
                       soft_breaks,max_line,mean_line,
                       (len(eol) if n_lines else 0),
                       checksum_bytes,line_lengths]
        container_bytes=[split,header_fields,data_bytes,
                         total_bytes,n_lines,content_chars,
                         escaped_triplets,byte_pad_bits,data_bits,
                         1,[len(header_line),len(body),
                            len(footer_line)],
                         [content_limit,label,data_bytes],label,
                         litws,dict_bytes,1,0,[data_bytes],0,0,
                         "percent-encoding"]
        dec_ok=True
        try:
            btext=text
            if fmt!="no-header-footer":
                assert btext.startswith(header_line)
                btext=btext[len(header_line):]
                assert btext.endswith(footer_line)
                btext=btext[:-len(footer_line)]
            assert btext==body
            if btext:
                assert btext.endswith(eol)
                raw_lines=btext[:-len(eol)].split(eol)
            else:
                raw_lines=[]
            assert len(raw_lines)==n_lines
            for i,ln in enumerate(raw_lines):
                assert not ln.endswith(b" ")
                assert not ln.endswith(b"\t")
                if content_limit:
                    assert len(ln)<=content_limit
            joined=b"".join(raw_lines)
            assert len(joined)==content_chars
            dec=bytearray(); i=0
            hexdigits=(b"0123456789abcdef" if fmt=="lowerhex"
                       else b"0123456789ABCDEF")
            unres=set(b"ABCDEFGHIJKLMNOPQRSTUVWXYZ"
                      b"abcdefghijklmnopqrstuvwxyz"
                      b"0123456789-._~")
            if fmt=="esc-tilde": unres.discard(126)
            if fmt=="subdelims":
                unres|=set(b"!$&'()*+,;=")
            if fmt=="pathstyle": unres|=set(b"/:")
            while i<len(joined):
                c=joined[i]
                if c==37:
                    h=joined[i+1:i+3]
                    assert len(h)==2
                    assert h[0] in hexdigits and h[1] in hexdigits
                    dec.append(int(h.decode(),16)); i+=3
                elif fmt=="form" and c==43:
                    dec.append(32); i+=1
                else:
                    assert c in unres
                    dec.append(c); i+=1
            dec_enc=bytes(dec)
            assert dec_enc==raw_for_enc
            re_body,re_qs=_pct_body(dec_enc)
            assert re_body==body
            assert re_qs["literal_chars"]==literal_chars
            assert re_qs["escaped_triplets"]==escaped_triplets
            assert (re_qs["litws"],re_qs["escws"])==(litws,escws)
            assert re_qs["soft_breaks"]==soft_breaks
            assert re_qs["line_lengths"]==line_lengths
            if fmt=="check":
                assert len(dec_enc)>=4
                dec_data=dec_enc[:-4]
                assert dec_enc[-4:]==hashlib.sha256(
                    hashlib.sha256(dec_data).digest()).digest()[:4]
            else:
                dec_data=dec_enc
            assert dec_data==raw_data
            assert len(dec_data)==data_bytes
        except Exception:
            dec_ok=False
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec_ok and dec==tokens and
                        len(packed)==(N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[0,1,N,N,N,0,0,total_bytes-data_bytes,
                        data_bytes,0,N,0,0,N,0]]
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=0,
                    short_total=byte_pad_bits,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=1,block_size=4096,
                    block_sizes=[N],block_starts=[0],
                    block_headers=[total_bytes-data_bytes],
                    n_chunks=n_lines,chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([byte_pad_bits],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([total_bytes-data_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=total_bytes-data_bytes,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,padding=byte_pad_bits,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=0,end_bytes=0,record_pad=0,
                    total_bytes=total_bytes,chksum=escaped_triplets)
    def _puny_encode(tokens,fmt="primary",
                   container_excluded=False,
                   header_footer_excluded=False,
                   padding_excluded=False,
                   crlfs_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
            raw_data=bytes(index[t]&255 for t in tokens)
        elif data_mode=="utf8":
            raw_data=b"".join(t.encode()+b"\n" for t in tokens)
            data_bytes=len(raw_data); data_bits=8*data_bytes
            dict_bytes=0
        elif data_mode=="dict":
            dict_raw=b"".join(a.encode()+b"\n" for a in alpha)
            dict_bytes=len(dict_raw)
            raw_data=dict_raw+bytes(packed)
            data_bytes=len(raw_data); data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0; raw_data=bytes(packed)
        byte_pad_bits=data_bytes*8-data_bits
        content_limit=64; label="IDENTIFIERS"
        if fmt=="line76": content_limit=76
        elif fmt=="line72": content_limit=72
        elif fmt=="nowrap": content_limit=0
        elif fmt=="longlabel": label="IDENTIFIERS DATA"
        eol=b"\n" if fmt=="lf" else b"\r\n"
        header_line=("-----BEGIN %s-----"%label).encode()+eol
        footer_line=("-----END %s-----"%label).encode()+eol
        header_eol=len(eol); footer_eol=len(eol)
        raw_for_enc=raw_data
        checksum_bytes=0
        if fmt=="check":
            raw_for_enc=raw_data+hashlib.sha256(
                hashlib.sha256(raw_data).digest()).digest()[:4]
            checksum_bytes=4
        # RFC 3492 punycode, pinned rendering: map each
        # data byte b to code point U+0100+b (all
        # non-basic, labelled byte-to-codepoint map),
        # encode with stdlib punycode codec (no xn--
        # prefix, no IDNA/nameprep), body wrapped at
        # exactly 64 chars per physical line except
        # possibly the last, CRLF lines, final CRLF.
        offset=256
        if fmt=="offset200": offset=512
        elif fmt=="basic": offset=0
        def _puny_body(data):
            mapped="".join(chr(offset+byte) for byte in data)
            basic=sum(1 for ch in mapped if ord(ch)<128)
            nonbasic=len(mapped)-basic
            error=""; prefix_len=0
            if fmt=="idna":
                try:
                    enc=mapped.encode("idna")
                except Exception as exc:
                    enc=b""; error=(type(exc).__name__+": "+
                                    str(exc))
            else:
                enc=mapped.encode("punycode")
                if fmt=="xn":
                    enc=b"xn--"+enc; prefix_len=4
                elif fmt=="upper":
                    enc=enc.upper()
            if fmt=="idna" and enc.startswith(b"xn--"):
                prefix_len=4
            delim_positions=[i for i,c in enumerate(enc)
                             if c==45]
            if content_limit:
                contents=[enc[i:i+content_limit]
                          for i in range(0,len(enc),
                                         content_limit)]
            else:
                contents=[enc] if enc else []
            body=b"".join(c+eol for c in contents)
            stats=dict(
                literal_chars=basic,
                escaped_triplets=nonbasic,
                litws=len(delim_positions),
                escws=prefix_len,
                content_chars=sum(len(c) for c in contents),
                n_lines=len(contents),
                soft_breaks=max(0,len(contents)-1),
                line_lengths=[len(c) for c in contents],
                contents=contents,
                delim_positions=delim_positions,
                error=error,enc=enc)
            return body,stats
        body,qs=_puny_body(raw_for_enc)
        literal_chars=qs["literal_chars"]
        escaped_triplets=qs["escaped_triplets"]
        litws=qs["litws"]; escws=qs["escws"]
        content_chars=qs["content_chars"]
        n_lines=qs["n_lines"]; soft_breaks=qs["soft_breaks"]
        line_lengths=qs["line_lengths"]
        max_line=max(line_lengths) if line_lengths else 0
        mean_line=(r(sum(line_lengths)/len(line_lengths))
                   if line_lengths else 0.0)
        body_ending_bytes=(n_lines*len(eol)
                           if n_lines else 0)
        encoded_total=content_chars
        groups=len(raw_for_enc)
        padding_chars=escaped_triplets
        if fmt=="no-header-footer":
            text=body
        else:
            text=header_line+body+footer_line
        total_bytes=len(text)
        if header_footer_excluded:
            total_bytes-=(len(header_line)+len(footer_line))
        if crlfs_excluded:
            total_bytes-=(body_ending_bytes+
                          header_eol+footer_eol)
        B=8*total_bytes
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        payload=data_bits; header=B-payload
        control_total=B-8*data_bytes
        if container_excluded: control_total=0
        split=[len(header_line)-header_eol,header_eol,
               literal_chars,escaped_triplets,content_chars,
               content_limit,body_ending_bytes,
               len(footer_line)-footer_eol,footer_eol,
               len(text),n_lines,data_bytes,data_bits,
               byte_pad_bits,soft_breaks,groups]
        header_fields=[content_limit,label,len(header_line),
                       len(footer_line),content_chars,
                       escaped_triplets,n_lines,data_bytes,
                       len(text),literal_chars,litws,escws,
                       soft_breaks,max_line,mean_line,
                       (len(eol) if n_lines else 0),
                       checksum_bytes,line_lengths,
                       qs["delim_positions"],offset,
                       qs["error"]]
        container_bytes=[split,header_fields,data_bytes,
                         total_bytes,n_lines,content_chars,
                         escaped_triplets,byte_pad_bits,data_bits,
                         1,[len(header_line),len(body),
                            len(footer_line)],
                         [content_limit,label,data_bytes],label,
                         litws,dict_bytes,1,0,[data_bytes],0,0,
                         "punycode"]
        dec_ok=True
        try:
            btext=text
            if fmt!="no-header-footer":
                assert btext.startswith(header_line)
                btext=btext[len(header_line):]
                assert btext.endswith(footer_line)
                btext=btext[:-len(footer_line)]
            assert btext==body
            if btext:
                assert btext.endswith(eol)
                raw_lines=btext[:-len(eol)].split(eol)
            else:
                raw_lines=[]
            assert len(raw_lines)==n_lines
            for i,ln in enumerate(raw_lines):
                assert not ln.endswith(b" ")
                assert not ln.endswith(b"\t")
                if content_limit:
                    assert len(ln)<=content_limit
            joined=b"".join(raw_lines)
            assert len(joined)==content_chars
            assert not qs["error"]
            assert joined==qs["enc"]
            if fmt=="primary":
                assert all(c<128 for c in joined)
                assert not any(65<=c<=90 for c in joined)
            if fmt=="idna":
                mapped_dec=joined.decode("idna")
            else:
                enc_dec=joined
                if fmt=="xn":
                    assert enc_dec.startswith(b"xn--")
                    enc_dec=enc_dec[4:]
                elif fmt=="upper":
                    assert enc_dec==enc_dec.upper()
                    enc_dec=enc_dec.lower()
                mapped_dec=enc_dec.decode("punycode")
            assert all(offset<=ord(ch)<=offset+255
                       for ch in mapped_dec)
            dec_enc=bytes(ord(ch)-offset
                          for ch in mapped_dec)
            assert dec_enc==raw_for_enc
            re_body,re_qs=_puny_body(dec_enc)
            assert re_body==body
            assert re_qs["literal_chars"]==literal_chars
            assert re_qs["escaped_triplets"]==escaped_triplets
            assert (re_qs["litws"],re_qs["escws"])==(litws,escws)
            assert re_qs["soft_breaks"]==soft_breaks
            assert re_qs["line_lengths"]==line_lengths
            assert re_qs["delim_positions"]==qs["delim_positions"]
            if fmt=="check":
                assert len(dec_enc)>=4
                dec_data=dec_enc[:-4]
                assert dec_enc[-4:]==hashlib.sha256(
                    hashlib.sha256(dec_data).digest()).digest()[:4]
            else:
                dec_data=dec_enc
            assert dec_data==raw_data
            assert len(dec_data)==data_bytes
        except Exception:
            dec_ok=False
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec_ok and dec==tokens and
                        len(packed)==(N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[0,1,N,N,N,0,0,total_bytes-data_bytes,
                        data_bytes,0,N,0,0,N,0]]
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=0,
                    short_total=byte_pad_bits,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=1,block_size=4096,
                    block_sizes=[N],block_starts=[0],
                    block_headers=[total_bytes-data_bytes],
                    n_chunks=n_lines,chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([byte_pad_bits],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([total_bytes-data_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=total_bytes-data_bytes,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,padding=byte_pad_bits,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=0,end_bytes=0,record_pad=0,
                    total_bytes=total_bytes,chksum=escaped_triplets)
    def _utf7_encode(tokens,fmt="primary",
                   container_excluded=False,
                   header_footer_excluded=False,
                   padding_excluded=False,
                   crlfs_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
            raw_data=bytes(index[t]&255 for t in tokens)
        elif data_mode=="utf8":
            raw_data=b"".join(t.encode()+b"\n" for t in tokens)
            data_bytes=len(raw_data); data_bits=8*data_bytes
            dict_bytes=0
        elif data_mode=="dict":
            dict_raw=b"".join(a.encode()+b"\n" for a in alpha)
            dict_bytes=len(dict_raw)
            raw_data=dict_raw+bytes(packed)
            data_bytes=len(raw_data); data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0; raw_data=bytes(packed)
        byte_pad_bits=data_bytes*8-data_bits
        content_limit=64; label="IDENTIFIERS"
        if fmt=="line76": content_limit=76
        elif fmt=="line72": content_limit=72
        elif fmt=="nowrap": content_limit=0
        elif fmt=="longlabel": label="IDENTIFIERS DATA"
        eol=b"\n" if fmt=="lf" else b"\r\n"
        header_line=("-----BEGIN %s-----"%label).encode()+eol
        footer_line=("-----END %s-----"%label).encode()+eol
        header_eol=len(eol); footer_eol=len(eol)
        raw_for_enc=raw_data
        checksum_bytes=0
        if fmt=="check":
            raw_for_enc=raw_data+hashlib.sha256(
                hashlib.sha256(raw_data).digest()).digest()[:4]
            checksum_bytes=4
        # RFC 2152 UTF-7, pinned rendering: map each
        # data byte b to code point U+0100+b (all
        # non-direct, labelled byte-to-codepoint map),
        # encode with stdlib utf-7 codec (shifted
        # sequences '+' + modified base64 UTF-16BE +
        # '-' terminator where codec emits it), body
        # wrapped exactly 64 chars/line except last,
        # CRLF lines, final CRLF.
        offset=256
        if fmt=="offset200": offset=512
        elif fmt=="direct": offset=0
        DIRECT=set([9,10,13]+list(range(32,127)))-{43,92,126}
        OPTIONAL=set(b'!"#$%*;<=>@[]^_`{|}')
        def _utf7_body(data):
            mapped="".join(chr(offset+byte) for byte in data)
            if fmt=="direct":
                basic=sum(1 for ch in mapped if ord(ch) in DIRECT)
            elif fmt=="optdirect":
                basic=sum(1 for ch in mapped if ord(ch) in DIRECT and ord(ch) not in OPTIONAL)
            else:
                basic=sum(1 for ch in mapped if ord(ch) in DIRECT)
            nonbasic=len(mapped)-basic
            error=""
            if fmt=="optdirect":
                # optional-direct set also shifted (labelled):
                # custom shifted runs, modified base64 of
                # UTF-16BE, '-' terminator at run end.
                import base64 as _b64
                out=bytearray(); run=[]
                def flush():
                    if run:
                        raw="".join(run).encode("utf-16-be")
                        out.extend(b"+"+_b64.b64encode(raw).rstrip(b"=")+b"-")
                        run.clear()
                for ch in mapped:
                    if ord(ch) in DIRECT and ord(ch) not in OPTIONAL:
                        flush(); out.extend(ch.encode())
                    elif ch=="+":
                        flush(); out.extend(b"+-")
                    else:
                        run.append(ch)
                flush(); enc=bytes(out)
            else:
                enc=mapped.encode("utf-7")
                if fmt=="imap":
                    enc=enc.replace(b"/",b",")
            shift_positions=[]; term_positions=[]
            _i=0
            while _i<len(enc):
                if enc[_i]==43:
                    shift_positions.append(_i)
                    if _i+1<len(enc) and enc[_i+1]==45:
                        term_positions.append(_i+1); _i+=2; continue
                    _i+=1
                    while _i<len(enc) and (65<=enc[_i]<=90 or 97<=enc[_i]<=122 or 48<=enc[_i]<=57 or enc[_i] in (43,47,44)):
                        _i+=1
                    if _i<len(enc) and enc[_i]==45:
                        term_positions.append(_i); _i+=1
                else:
                    _i+=1
            if content_limit:
                contents=[enc[i:i+content_limit]
                          for i in range(0,len(enc),
                                         content_limit)]
            else:
                contents=[enc] if enc else []
            body=b"".join(c+eol for c in contents)
            stats=dict(
                literal_chars=basic,
                escaped_triplets=nonbasic,
                litws=len(shift_positions),
                escws=len(term_positions),
                content_chars=sum(len(c) for c in contents),
                n_lines=len(contents),
                soft_breaks=max(0,len(contents)-1),
                line_lengths=[len(c) for c in contents],
                contents=contents,
                delim_positions=shift_positions,
                term_positions=term_positions,
                error=error,enc=enc)
            return body,stats
        body,qs=_utf7_body(raw_for_enc)
        literal_chars=qs["literal_chars"]
        escaped_triplets=qs["escaped_triplets"]
        litws=qs["litws"]; escws=qs["escws"]
        content_chars=qs["content_chars"]
        n_lines=qs["n_lines"]; soft_breaks=qs["soft_breaks"]
        line_lengths=qs["line_lengths"]
        max_line=max(line_lengths) if line_lengths else 0
        mean_line=(r(sum(line_lengths)/len(line_lengths))
                   if line_lengths else 0.0)
        body_ending_bytes=(n_lines*len(eol)
                           if n_lines else 0)
        encoded_total=content_chars
        groups=len(raw_for_enc)
        padding_chars=escaped_triplets
        if fmt=="no-header-footer":
            text=body
        else:
            text=header_line+body+footer_line
        total_bytes=len(text)
        if header_footer_excluded:
            total_bytes-=(len(header_line)+len(footer_line))
        if crlfs_excluded:
            total_bytes-=(body_ending_bytes+
                          header_eol+footer_eol)
        B=8*total_bytes
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        payload=data_bits; header=B-payload
        control_total=B-8*data_bytes
        if container_excluded: control_total=0
        split=[len(header_line)-header_eol,header_eol,
               literal_chars,escaped_triplets,content_chars,
               content_limit,body_ending_bytes,
               len(footer_line)-footer_eol,footer_eol,
               len(text),n_lines,data_bytes,data_bits,
               byte_pad_bits,soft_breaks,groups]
        header_fields=[content_limit,label,len(header_line),
                       len(footer_line),content_chars,
                       escaped_triplets,n_lines,data_bytes,
                       len(text),literal_chars,litws,escws,
                       soft_breaks,max_line,mean_line,
                       (len(eol) if n_lines else 0),
                       checksum_bytes,line_lengths,
                       qs["delim_positions"],offset,
                       [qs["term_positions"],qs["error"]]]
        container_bytes=[split,header_fields,data_bytes,
                         total_bytes,n_lines,content_chars,
                         escaped_triplets,byte_pad_bits,data_bits,
                         1,[len(header_line),len(body),
                            len(footer_line)],
                         [content_limit,label,data_bytes],label,
                         litws,dict_bytes,1,0,[data_bytes],0,0,
                         "utf7"]
        dec_ok=True
        try:
            btext=text
            if fmt!="no-header-footer":
                assert btext.startswith(header_line)
                btext=btext[len(header_line):]
                assert btext.endswith(footer_line)
                btext=btext[:-len(footer_line)]
            assert btext==body
            if btext:
                assert btext.endswith(eol)
                raw_lines=btext[:-len(eol)].split(eol)
            else:
                raw_lines=[]
            assert len(raw_lines)==n_lines
            for i,ln in enumerate(raw_lines):
                assert not ln.endswith(b" ")
                assert not ln.endswith(b"\t")
                if content_limit:
                    assert len(ln)<=content_limit
            joined=b"".join(raw_lines)
            assert len(joined)==content_chars
            assert not qs["error"]
            assert joined==qs["enc"]
            assert all(c<128 for c in joined)
            assert not any(ln.endswith(b" ") or ln.endswith(b"\t") for ln in raw_lines)
            enc_dec=joined
            if fmt=="imap":
                enc_dec=enc_dec.replace(b",",b"/")
            mapped_dec=enc_dec.decode("utf-7")
            assert all(offset<=ord(ch)<=offset+255
                       for ch in mapped_dec)
            dec_enc=bytes(ord(ch)-offset
                          for ch in mapped_dec)
            assert dec_enc==raw_for_enc
            re_body,re_qs=_utf7_body(dec_enc)
            assert re_body==body
            assert re_qs["literal_chars"]==literal_chars
            assert re_qs["escaped_triplets"]==escaped_triplets
            assert (re_qs["litws"],re_qs["escws"])==(litws,escws)
            assert re_qs["soft_breaks"]==soft_breaks
            assert re_qs["line_lengths"]==line_lengths
            assert re_qs["delim_positions"]==qs["delim_positions"]
            assert re_qs["term_positions"]==qs["term_positions"]
            if fmt=="check":
                assert len(dec_enc)>=4
                dec_data=dec_enc[:-4]
                assert dec_enc[-4:]==hashlib.sha256(
                    hashlib.sha256(dec_data).digest()).digest()[:4]
            else:
                dec_data=dec_enc
            assert dec_data==raw_data
            assert len(dec_data)==data_bytes
        except Exception:
            dec_ok=False
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec_ok and dec==tokens and
                        len(packed)==(N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[0,1,N,N,N,0,0,total_bytes-data_bytes,
                        data_bytes,0,N,0,0,N,0]]
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=0,
                    short_total=byte_pad_bits,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=1,block_size=4096,
                    block_sizes=[N],block_starts=[0],
                    block_headers=[total_bytes-data_bytes],
                    n_chunks=n_lines,chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([byte_pad_bits],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([total_bytes-data_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=total_bytes-data_bytes,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,padding=byte_pad_bits,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=0,end_bytes=0,record_pad=0,
                    total_bytes=total_bytes,chksum=escaped_triplets)
    def _uesc_encode(tokens,fmt="primary",
                   container_excluded=False,
                   header_footer_excluded=False,
                   padding_excluded=False,
                   crlfs_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
            raw_data=bytes(index[t]&255 for t in tokens)
        elif data_mode=="utf8":
            raw_data=b"".join(t.encode()+b"\n" for t in tokens)
            data_bytes=len(raw_data); data_bits=8*data_bytes
            dict_bytes=0
        elif data_mode=="dict":
            dict_raw=b"".join(a.encode()+b"\n" for a in alpha)
            dict_bytes=len(dict_raw)
            raw_data=dict_raw+bytes(packed)
            data_bytes=len(raw_data); data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0; raw_data=bytes(packed)
        byte_pad_bits=data_bytes*8-data_bits
        content_limit=64; label="IDENTIFIERS"
        if fmt=="line76": content_limit=76
        elif fmt=="line72": content_limit=72
        elif fmt=="nowrap": content_limit=0
        elif fmt=="escape-boundary": content_limit=60
        elif fmt=="longlabel": label="IDENTIFIERS DATA"
        eol=b"\n" if fmt=="lf" else b"\r\n"
        header_line=("-----BEGIN %s-----"%label).encode()+eol
        footer_line=("-----END %s-----"%label).encode()+eol
        header_eol=len(eol); footer_eol=len(eol)
        raw_for_enc=raw_data
        checksum_bytes=0
        if fmt=="check":
            raw_for_enc=raw_data+hashlib.sha256(
                hashlib.sha256(raw_data).digest()).digest()[:4]
            checksum_bytes=4
        # RFC 2152 UTF-7, pinned rendering: map each
        # data byte b to code point U+0100+b (all
        # non-direct, labelled byte-to-codepoint map),
        # encode with stdlib utf-7 codec (shifted
        # sequences '+' + modified base64 UTF-16BE +
        # '-' terminator where codec emits it), body
        # wrapped exactly 64 chars/line except last,
        # CRLF lines, final CRLF.
        offset=256
        if fmt=="offset200": offset=512
        elif fmt in ("direct","xesc"): offset=0
        def _uesc_body(data):
            # Pinned PEM-style Unicode-escape rendering:
            # byte b -> U+0100+b -> exactly 6 ASCII chars
            # backslash,u,4 uppercase hex; no separators;
            # wrap exactly 64 chars/line (may split escape).
            toks=[]; literal=0; escapes=0; backslash=0
            marker=0; hexvals=[]
            for byte in data:
                if fmt=="lowercase":
                    tok="\\u%04x"%(offset+byte)
                elif fmt=="bigU":
                    tok="\\U%08X"%(offset+byte)
                elif fmt=="xesc":
                    tok="\\x%02X"%byte
                elif fmt=="html":
                    tok="&#x%X;"%(offset+byte)
                elif fmt=="direct":
                    if 32<=byte<=126 and byte!=92:
                        tok=chr(byte); literal+=1; toks.append(tok); continue
                    tok="\\u%04X"%byte
                else:
                    tok="\\u%04X"%(offset+byte)
                escapes+=1; toks.append(tok)
                backslash+=tok.count("\\")
                marker+=sum(tok.count(c) for c in "uUx#")
                hexpart=tok[2:] if tok.startswith("\\") else tok[3:-1]
                hexvals.extend(int(c,16) for c in hexpart)
            enc="".join(toks).encode("ascii")
            if fmt=="escape-boundary":
                contents=[]; cur=b""
                for tok in toks:
                    tb=tok.encode("ascii")
                    if cur and len(cur)+len(tb)>60:
                        contents.append(cur); cur=b""
                    cur+=tb
                if cur: contents.append(cur)
            elif content_limit:
                contents=[enc[i:i+content_limit]
                          for i in range(0,len(enc),content_limit)]
            else:
                contents=[enc] if enc else []
            body=b"".join(c+eol for c in contents)
            hexdist=[hexvals.count(v) for v in range(16)]
            stats=dict(
                literal_chars=literal,
                escaped_triplets=escapes,
                litws=backslash,
                escws=marker,
                content_chars=sum(len(c) for c in contents),
                n_lines=len(contents),
                soft_breaks=max(0,len(contents)-1),
                line_lengths=[len(c) for c in contents],
                contents=contents,
                delim_positions=hexdist,
                term_positions=[len(hexvals)],
                error="",enc=enc)
            return body,stats
        body,qs=_uesc_body(raw_for_enc)
        literal_chars=qs["literal_chars"]
        escaped_triplets=qs["escaped_triplets"]
        litws=qs["litws"]; escws=qs["escws"]
        content_chars=qs["content_chars"]
        n_lines=qs["n_lines"]; soft_breaks=qs["soft_breaks"]
        line_lengths=qs["line_lengths"]
        max_line=max(line_lengths) if line_lengths else 0
        mean_line=(r(sum(line_lengths)/len(line_lengths))
                   if line_lengths else 0.0)
        body_ending_bytes=(n_lines*len(eol)
                           if n_lines else 0)
        encoded_total=content_chars
        groups=len(raw_for_enc)
        padding_chars=escaped_triplets
        if fmt=="no-header-footer":
            text=body
        else:
            text=header_line+body+footer_line
        total_bytes=len(text)
        if header_footer_excluded:
            total_bytes-=(len(header_line)+len(footer_line))
        if crlfs_excluded:
            total_bytes-=(body_ending_bytes+
                          header_eol+footer_eol)
        B=8*total_bytes
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        payload=data_bits; header=B-payload
        control_total=B-8*data_bytes
        if container_excluded: control_total=0
        split=[len(header_line)-header_eol,header_eol,
               literal_chars,escaped_triplets,content_chars,
               content_limit,body_ending_bytes,
               len(footer_line)-footer_eol,footer_eol,
               len(text),n_lines,data_bytes,data_bits,
               byte_pad_bits,soft_breaks,groups]
        header_fields=[content_limit,label,len(header_line),
                       len(footer_line),content_chars,
                       escaped_triplets,n_lines,data_bytes,
                       len(text),literal_chars,litws,escws,
                       soft_breaks,max_line,mean_line,
                       (len(eol) if n_lines else 0),
                       checksum_bytes,line_lengths,
                       qs["delim_positions"],offset,
                       [qs["term_positions"],qs["error"]]]
        container_bytes=[split,header_fields,data_bytes,
                         total_bytes,n_lines,content_chars,
                         escaped_triplets,byte_pad_bits,data_bits,
                         1,[len(header_line),len(body),
                            len(footer_line)],
                         [content_limit,label,data_bytes],label,
                         litws,dict_bytes,1,0,[data_bytes],0,0,
                         "unicode-escape"]
        dec_ok=True
        try:
            btext=text
            if fmt!="no-header-footer":
                assert btext.startswith(header_line)
                btext=btext[len(header_line):]
                assert btext.endswith(footer_line)
                btext=btext[:-len(footer_line)]
            assert btext==body
            if btext:
                assert btext.endswith(eol)
                raw_lines=btext[:-len(eol)].split(eol)
            else:
                raw_lines=[]
            assert len(raw_lines)==n_lines
            for i,ln in enumerate(raw_lines):
                assert not ln.endswith(b" ")
                assert not ln.endswith(b"\t")
                if content_limit:
                    assert len(ln)<=content_limit
            joined=b"".join(raw_lines)
            assert len(joined)==content_chars
            assert not qs["error"]
            assert joined==qs["enc"]
            assert all(c<128 for c in joined)
            assert not any(ln.endswith(b" ") or ln.endswith(b"\t") for ln in raw_lines)
            assert joined==qs["enc"]
            # strict parse of consecutive escapes
            txt=joined.decode("ascii"); dec_list=[]; i=0
            while i<len(txt):
                if fmt=="html":
                    assert txt[i:i+3]=="&#x" and txt[i+6]==";"
                    cp=int(txt[i+3:i+6],16); assert offset<=cp<=offset+255
                    dec_list.append(cp-offset); i+=7
                elif fmt=="bigU":
                    assert txt[i:i+2]=="\\U"
                    hx=txt[i+2:i+10]; assert len(hx)==8 and hx==hx.upper()
                    cp=int(hx,16); assert offset<=cp<=offset+255
                    dec_list.append(cp-offset); i+=10
                elif fmt=="xesc":
                    assert txt[i:i+2]=="\\x"
                    hx=txt[i+2:i+4]; assert len(hx)==2 and hx==hx.upper()
                    dec_list.append(int(hx,16)); i+=4
                elif fmt=="direct" and txt[i]!="\\":
                    assert 32<=ord(txt[i])<=126
                    dec_list.append(ord(txt[i])); i+=1
                else:
                    assert txt[i:i+2]=="\\u",txt[i:i+6]
                    hx=txt[i+2:i+6]; assert len(hx)==4
                    if fmt=="lowercase":
                        assert hx==hx.lower()
                    else:
                        assert hx==hx.upper(),hx
                    cp=int(hx,16)
                    if fmt=="direct":
                        assert cp<32 or cp==92 or cp>126
                        dec_list.append(cp)
                    else:
                        assert offset<=cp<=offset+255
                        dec_list.append(cp-offset)
                    i+=6
            dec_enc=bytes(dec_list)
            assert dec_enc==raw_for_enc
            re_body,re_qs=_uesc_body(dec_enc)
            assert re_body==body
            assert re_qs["literal_chars"]==literal_chars
            assert re_qs["escaped_triplets"]==escaped_triplets
            assert (re_qs["litws"],re_qs["escws"])==(litws,escws)
            assert re_qs["soft_breaks"]==soft_breaks
            assert re_qs["line_lengths"]==line_lengths
            assert re_qs["delim_positions"]==qs["delim_positions"]
            assert re_qs["term_positions"]==qs["term_positions"]
            if fmt=="check":
                assert len(dec_enc)>=4
                dec_data=dec_enc[:-4]
                assert dec_enc[-4:]==hashlib.sha256(
                    hashlib.sha256(dec_data).digest()).digest()[:4]
            else:
                dec_data=dec_enc
            assert dec_data==raw_data
            assert len(dec_data)==data_bytes
        except Exception:
            dec_ok=False
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec_ok and dec==tokens and
                        len(packed)==(N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[0,1,N,N,N,0,0,total_bytes-data_bytes,
                        data_bytes,0,N,0,0,N,0]]
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=0,
                    short_total=byte_pad_bits,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=1,block_size=4096,
                    block_sizes=[N],block_starts=[0],
                    block_headers=[total_bytes-data_bytes],
                    n_chunks=n_lines,chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([byte_pad_bits],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([total_bytes-data_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=total_bytes-data_bytes,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,padding=byte_pad_bits,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=0,end_bytes=0,record_pad=0,
                    total_bytes=total_bytes,chksum=escaped_triplets)
    def _hent_encode(tokens,fmt="primary",
                   container_excluded=False,
                   header_footer_excluded=False,
                   padding_excluded=False,
                   crlfs_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
            raw_data=bytes(index[t]&255 for t in tokens)
        elif data_mode=="utf8":
            raw_data=b"".join(t.encode()+b"\n" for t in tokens)
            data_bytes=len(raw_data); data_bits=8*data_bytes
            dict_bytes=0
        elif data_mode=="dict":
            dict_raw=b"".join(a.encode()+b"\n" for a in alpha)
            dict_bytes=len(dict_raw)
            raw_data=dict_raw+bytes(packed)
            data_bytes=len(raw_data); data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0; raw_data=bytes(packed)
        byte_pad_bits=data_bytes*8-data_bits
        content_limit=64; label="IDENTIFIERS"
        if fmt=="line76": content_limit=76
        elif fmt=="line72": content_limit=72
        elif fmt=="nowrap": content_limit=0
        elif fmt=="entity-boundary": content_limit=63
        elif fmt=="longlabel": label="IDENTIFIERS DATA"
        eol=b"\n" if fmt=="lf" else b"\r\n"
        header_line=("-----BEGIN %s-----"%label).encode()+eol
        footer_line=("-----END %s-----"%label).encode()+eol
        header_eol=len(eol); footer_eol=len(eol)
        raw_for_enc=raw_data
        checksum_bytes=0
        if fmt=="check":
            raw_for_enc=raw_data+hashlib.sha256(
                hashlib.sha256(raw_data).digest()).digest()[:4]
            checksum_bytes=4
        # RFC 2152 UTF-7, pinned rendering: map each
        # data byte b to code point U+0100+b (all
        # non-direct, labelled byte-to-codepoint map),
        # encode with stdlib utf-7 codec (shifted
        # sequences '+' + modified base64 UTF-16BE +
        # '-' terminator where codec emits it), body
        # wrapped exactly 64 chars/line except last,
        # CRLF lines, final CRLF.
        offset=256
        if fmt=="offset200": offset=512
        elif fmt=="xesc": offset=0
        def _uesc_body(data):
            # Pinned PEM-style Unicode-escape rendering:
            # byte b -> U+0100+b -> exactly 6 ASCII chars
            # backslash,u,4 uppercase hex; no separators;
            # wrap exactly 64 chars/line (may split escape).
            toks=[]; literal=0; escapes=0; backslash=0
            marker=0; hexvals=[]
            import html.entities as _he
            _named={38:"amp",60:"lt",62:"gt",34:"quot",39:"apos"}
            for byte in data:
                if fmt=="lowercase":
                    tok="&#x%03x;"%(offset+byte)
                elif fmt=="decimal":
                    tok="&#%d;"%(offset+byte)
                elif fmt=="fourhex":
                    tok="&#x%04X;"%(offset+byte)
                elif fmt=="minimal":
                    tok="&#x%X;"%(offset+byte)
                elif fmt=="named":
                    _nm=_he.codepoint2name.get(offset+byte)
                    tok=("&%s;"%_nm) if _nm else "&#x%03X;"%(offset+byte)
                elif fmt=="uesc":
                    tok="\\u%04X"%(offset+byte)
                elif fmt=="css":
                    tok="\\%X "%(offset+byte)
                elif fmt=="xesc":
                    tok="\\x%02X"%byte
                elif fmt=="direct":
                    if 32<=byte<=126 and byte not in _named:
                        tok=chr(byte); literal+=1; toks.append(tok); continue
                    if byte in _named:
                        tok="&%s;"%_named[byte]
                    else:
                        tok="&#x%03X;"%(offset+byte)
                else:
                    tok="&#x%03X;"%(offset+byte)
                escapes+=1; toks.append(tok)
                if tok.startswith("&#x"):
                    hexvals.extend(int(c,16) for c in tok[3:-1])
                elif tok.startswith("\\u"):
                    hexvals.extend(int(c,16) for c in tok[2:])
                elif tok.startswith("\\x"):
                    hexvals.extend(int(c,16) for c in tok[2:])
                elif tok.startswith("\\"):
                    hexvals.extend(int(c,16) for c in tok[1:].strip())
            enc="".join(toks).encode("ascii")
            if fmt=="entity-boundary":
                contents=[]; cur=b""
                for tok in toks:
                    tb=tok.encode("ascii")
                    if cur and len(cur)+len(tb)>63:
                        contents.append(cur); cur=b""
                    cur+=tb
                if cur: contents.append(cur)
            elif content_limit:
                contents=[enc[i:i+content_limit]
                          for i in range(0,len(enc),content_limit)]
            else:
                contents=[enc] if enc else []
            body=b"".join(c+eol for c in contents)
            backslash=enc.count(b"&"); marker=enc.count(b"#")
            hexdist=[hexvals.count(v) for v in range(16)]
            stats=dict(
                literal_chars=literal,
                escaped_triplets=escapes,
                litws=backslash,
                escws=marker,
                content_chars=sum(len(c) for c in contents),
                n_lines=len(contents),
                soft_breaks=max(0,len(contents)-1),
                line_lengths=[len(c) for c in contents],
                contents=contents,
                delim_positions=hexdist,
                term_positions=[len(hexvals)],
                error="",enc=enc)
            return body,stats
        body,qs=_uesc_body(raw_for_enc)
        literal_chars=qs["literal_chars"]
        escaped_triplets=qs["escaped_triplets"]
        litws=qs["litws"]; escws=qs["escws"]
        content_chars=qs["content_chars"]
        n_lines=qs["n_lines"]; soft_breaks=qs["soft_breaks"]
        line_lengths=qs["line_lengths"]
        max_line=max(line_lengths) if line_lengths else 0
        mean_line=(r(sum(line_lengths)/len(line_lengths))
                   if line_lengths else 0.0)
        body_ending_bytes=(n_lines*len(eol)
                           if n_lines else 0)
        encoded_total=content_chars
        groups=len(raw_for_enc)
        padding_chars=escaped_triplets
        if fmt=="no-header-footer":
            text=body
        else:
            text=header_line+body+footer_line
        total_bytes=len(text)
        if header_footer_excluded:
            total_bytes-=(len(header_line)+len(footer_line))
        if crlfs_excluded:
            total_bytes-=(body_ending_bytes+
                          header_eol+footer_eol)
        B=8*total_bytes
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        payload=data_bits; header=B-payload
        control_total=B-8*data_bytes
        if container_excluded: control_total=0
        split=[len(header_line)-header_eol,header_eol,
               literal_chars,escaped_triplets,content_chars,
               content_limit,body_ending_bytes,
               len(footer_line)-footer_eol,footer_eol,
               len(text),n_lines,data_bytes,data_bits,
               byte_pad_bits,soft_breaks,groups]
        header_fields=[content_limit,label,len(header_line),
                       len(footer_line),content_chars,
                       escaped_triplets,n_lines,data_bytes,
                       len(text),literal_chars,litws,escws,
                       soft_breaks,max_line,mean_line,
                       (len(eol) if n_lines else 0),
                       checksum_bytes,line_lengths,
                       qs["delim_positions"],offset,
                       [qs["term_positions"],qs["error"]]]
        container_bytes=[split,header_fields,data_bytes,
                         total_bytes,n_lines,content_chars,
                         escaped_triplets,byte_pad_bits,data_bits,
                         1,[len(header_line),len(body),
                            len(footer_line)],
                         [content_limit,label,data_bytes],label,
                         litws,dict_bytes,1,0,[data_bytes],0,0,
                         "html-entity"]
        dec_ok=True
        try:
            btext=text
            if fmt!="no-header-footer":
                assert btext.startswith(header_line)
                btext=btext[len(header_line):]
                assert btext.endswith(footer_line)
                btext=btext[:-len(footer_line)]
            assert btext==body
            if btext:
                assert btext.endswith(eol)
                raw_lines=btext[:-len(eol)].split(eol)
            else:
                raw_lines=[]
            assert len(raw_lines)==n_lines
            for i,ln in enumerate(raw_lines):
                assert not ln.endswith(b" ")
                assert not ln.endswith(b"\t")
                if content_limit:
                    assert len(ln)<=content_limit
            joined=b"".join(raw_lines)
            assert len(joined)==content_chars
            assert not qs["error"]
            assert joined==qs["enc"]
            assert all(c<128 for c in joined)
            assert not any(ln.endswith(b" ") or ln.endswith(b"\t") for ln in raw_lines)
            assert joined==qs["enc"]
            # strict parse of consecutive escapes
            txt=joined.decode("ascii"); dec_list=[]; i=0
            import html.entities as _he2
            _named_rev={"amp":38,"lt":60,"gt":62,"quot":34,"apos":39}
            while i<len(txt):
                if fmt=="uesc":
                    assert txt[i:i+2]=="\\u"; hx=txt[i+2:i+6]
                    assert len(hx)==4 and hx==hx.upper()
                    cp=int(hx,16); assert offset<=cp<=offset+255
                    dec_list.append(cp-offset); i+=6
                elif fmt=="css":
                    assert txt[i]=="\\"; j=txt.index(" ",i)
                    hx=txt[i+1:j]; assert hx and hx==hx.upper()
                    cp=int(hx,16); assert offset<=cp<=offset+255
                    assert hx==format(cp,"X")
                    dec_list.append(cp-offset); i=j+1
                elif fmt=="xesc":
                    assert txt[i:i+2]=="\\x"; hx=txt[i+2:i+4]
                    assert len(hx)==2 and hx==hx.upper()
                    dec_list.append(int(hx,16)); i+=4
                elif fmt=="direct" and txt[i]!="&":
                    assert 32<=ord(txt[i])<=126 and ord(txt[i]) not in _named_rev.values()
                    dec_list.append(ord(txt[i])); i+=1
                else:
                    assert txt[i]=="&",txt[i:i+8]
                    j=txt.index(";",i); ent=txt[i:j+1]
                    if ent.startswith("&#x"):
                        hx=ent[3:-1]; assert hx
                        if fmt=="lowercase": assert hx==hx.lower() and len(hx)==3
                        elif fmt=="fourhex": assert hx==hx.upper() and len(hx)==4
                        elif fmt=="minimal":
                            assert hx==hx.upper() and hx==format(int(hx,16),"X")
                        else: assert hx==hx.upper() and len(hx)==3,(fmt,hx)
                        cp=int(hx,16); assert offset<=cp<=offset+255
                        dec_list.append(cp-offset)
                    elif ent.startswith("&#"):
                        assert fmt=="decimal"
                        digs=ent[2:-1]; assert digs.isdigit() and str(int(digs))==digs
                        cp=int(digs); assert offset<=cp<=offset+255
                        dec_list.append(cp-offset)
                    else:
                        nm=ent[1:-1]; assert nm
                        if fmt=="direct":
                            assert nm in _named_rev; dec_list.append(_named_rev[nm])
                        else:
                            assert fmt=="named"
                            cp=_he2.name2codepoint[nm]
                            assert offset<=cp<=offset+255
                            dec_list.append(cp-offset)
                    i=j+1
            dec_enc=bytes(dec_list)
            assert dec_enc==raw_for_enc
            re_body,re_qs=_uesc_body(dec_enc)
            assert re_body==body
            assert re_qs["literal_chars"]==literal_chars
            assert re_qs["escaped_triplets"]==escaped_triplets
            assert (re_qs["litws"],re_qs["escws"])==(litws,escws)
            assert re_qs["soft_breaks"]==soft_breaks
            assert re_qs["line_lengths"]==line_lengths
            assert re_qs["delim_positions"]==qs["delim_positions"]
            assert re_qs["term_positions"]==qs["term_positions"]
            if fmt=="check":
                assert len(dec_enc)>=4
                dec_data=dec_enc[:-4]
                assert dec_enc[-4:]==hashlib.sha256(
                    hashlib.sha256(dec_data).digest()).digest()[:4]
            else:
                dec_data=dec_enc
            assert dec_data==raw_data
            assert len(dec_data)==data_bytes
        except Exception:
            dec_ok=False
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec_ok and dec==tokens and
                        len(packed)==(N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[0,1,N,N,N,0,0,total_bytes-data_bytes,
                        data_bytes,0,N,0,0,N,0]]
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=0,
                    short_total=byte_pad_bits,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=1,block_size=4096,
                    block_sizes=[N],block_starts=[0],
                    block_headers=[total_bytes-data_bytes],
                    n_chunks=n_lines,chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([byte_pad_bits],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([total_bytes-data_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=total_bytes-data_bytes,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,padding=byte_pad_bits,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=0,end_bytes=0,record_pad=0,
                    total_bytes=total_bytes,chksum=escaped_triplets)
    def _css_encode(tokens,fmt="primary",
                   container_excluded=False,
                   header_footer_excluded=False,
                   padding_excluded=False,
                   crlfs_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
            raw_data=bytes(index[t]&255 for t in tokens)
        elif data_mode=="utf8":
            raw_data=b"".join(t.encode()+b"\n" for t in tokens)
            data_bytes=len(raw_data); data_bits=8*data_bytes
            dict_bytes=0
        elif data_mode=="dict":
            dict_raw=b"".join(a.encode()+b"\n" for a in alpha)
            dict_bytes=len(dict_raw)
            raw_data=dict_raw+bytes(packed)
            data_bytes=len(raw_data); data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0; raw_data=bytes(packed)
        byte_pad_bits=data_bytes*8-data_bits
        content_limit=64; label="IDENTIFIERS"
        if fmt=="line76": content_limit=76
        elif fmt=="line72": content_limit=72
        elif fmt=="nowrap": content_limit=0
        elif fmt=="escape-boundary": content_limit=63
        elif fmt=="longlabel": label="IDENTIFIERS DATA"
        eol=b"\n" if fmt=="lf" else b"\r\n"
        header_line=("-----BEGIN %s-----"%label).encode()+eol
        footer_line=("-----END %s-----"%label).encode()+eol
        header_eol=len(eol); footer_eol=len(eol)
        raw_for_enc=raw_data
        checksum_bytes=0
        if fmt=="check":
            raw_for_enc=raw_data+hashlib.sha256(
                hashlib.sha256(raw_data).digest()).digest()[:4]
            checksum_bytes=4
        # RFC 2152 UTF-7, pinned rendering: map each
        # data byte b to code point U+0100+b (all
        # non-direct, labelled byte-to-codepoint map),
        # encode with stdlib utf-7 codec (shifted
        # sequences '+' + modified base64 UTF-16BE +
        # '-' terminator where codec emits it), body
        # wrapped exactly 64 chars/line except last,
        # CRLF lines, final CRLF.
        offset=256
        if fmt=="offset200": offset=512
        elif fmt=="xesc": offset=0
        def _uesc_body(data):
            # Pinned PEM-style Unicode-escape rendering:
            # byte b -> U+0100+b -> exactly 6 ASCII chars
            # backslash,u,4 uppercase hex; no separators;
            # wrap exactly 64 chars/line (may split escape).
            toks=[]; literal=0; escapes=0; backslash=0
            marker=0; hexvals=[]; lead0=0
            for byte in data:
                if fmt=="lowercase":
                    tok="\\%06x"%(offset+byte)
                elif fmt=="minimal":
                    tok="\\%X "%(offset+byte)
                elif fmt=="fourhex":
                    tok="\\%04X "%(offset+byte)
                elif fmt=="fivehex":
                    tok="\\%05X "%(offset+byte)
                elif fmt=="sixhex-space":
                    tok="\\%06X "%(offset+byte)
                elif fmt=="hent":
                    tok="&#x%03X;"%(offset+byte)
                elif fmt=="uesc":
                    tok="\\u%04X"%(offset+byte)
                elif fmt=="xesc":
                    tok="\\x%02X"%byte
                elif fmt=="direct":
                    if 32<=byte<=126 and byte!=92:
                        tok=chr(byte); literal+=1; toks.append(tok); continue
                    tok="\\%06X"%(offset+byte)
                else:
                    tok="\\%06X"%(offset+byte)
                escapes+=1; toks.append(tok)
                if tok.startswith("&#x"):
                    hx=tok[3:-1]
                elif tok.startswith("\\u") or tok.startswith("\\x"):
                    hx=tok[2:]
                elif tok.startswith("\\"):
                    hx=tok[1:].strip()
                else:
                    hx=""
                if hx:
                    hexvals.extend(int(c,16) for c in hx)
                    lead0+=len(hx)-len(hx.lstrip("0")) if hx.strip("0") else len(hx)
            enc="".join(toks).encode("ascii")
            if fmt=="escape-boundary":
                contents=[]; cur=b""
                for tok in toks:
                    tb=tok.encode("ascii")
                    if cur and len(cur)+len(tb)>63:
                        contents.append(cur); cur=b""
                    cur+=tb
                if cur: contents.append(cur)
            elif content_limit:
                contents=[enc[i:i+content_limit]
                          for i in range(0,len(enc),content_limit)]
            else:
                contents=[enc] if enc else []
            body=b"".join(c+eol for c in contents)
            backslash=enc.count(b"\\"); marker=lead0
            hexdist=[hexvals.count(v) for v in range(16)]
            stats=dict(
                literal_chars=literal,
                escaped_triplets=escapes,
                litws=backslash,
                escws=marker,
                content_chars=sum(len(c) for c in contents),
                n_lines=len(contents),
                soft_breaks=max(0,len(contents)-1),
                line_lengths=[len(c) for c in contents],
                contents=contents,
                delim_positions=hexdist,
                term_positions=[len(hexvals)],
                error="",enc=enc)
            return body,stats
        body,qs=_uesc_body(raw_for_enc)
        literal_chars=qs["literal_chars"]
        escaped_triplets=qs["escaped_triplets"]
        litws=qs["litws"]; escws=qs["escws"]
        content_chars=qs["content_chars"]
        n_lines=qs["n_lines"]; soft_breaks=qs["soft_breaks"]
        line_lengths=qs["line_lengths"]
        max_line=max(line_lengths) if line_lengths else 0
        mean_line=(r(sum(line_lengths)/len(line_lengths))
                   if line_lengths else 0.0)
        body_ending_bytes=(n_lines*len(eol)
                           if n_lines else 0)
        encoded_total=content_chars
        groups=len(raw_for_enc)
        padding_chars=escaped_triplets
        if fmt=="no-header-footer":
            text=body
        else:
            text=header_line+body+footer_line
        total_bytes=len(text)
        if header_footer_excluded:
            total_bytes-=(len(header_line)+len(footer_line))
        if crlfs_excluded:
            total_bytes-=(body_ending_bytes+
                          header_eol+footer_eol)
        B=8*total_bytes
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        payload=data_bits; header=B-payload
        control_total=B-8*data_bytes
        if container_excluded: control_total=0
        split=[len(header_line)-header_eol,header_eol,
               literal_chars,escaped_triplets,content_chars,
               content_limit,body_ending_bytes,
               len(footer_line)-footer_eol,footer_eol,
               len(text),n_lines,data_bytes,data_bits,
               byte_pad_bits,soft_breaks,groups]
        header_fields=[content_limit,label,len(header_line),
                       len(footer_line),content_chars,
                       escaped_triplets,n_lines,data_bytes,
                       len(text),literal_chars,litws,escws,
                       soft_breaks,max_line,mean_line,
                       (len(eol) if n_lines else 0),
                       checksum_bytes,line_lengths,
                       qs["delim_positions"],offset,
                       [qs["term_positions"],qs["error"]]]
        container_bytes=[split,header_fields,data_bytes,
                         total_bytes,n_lines,content_chars,
                         escaped_triplets,byte_pad_bits,data_bits,
                         1,[len(header_line),len(body),
                            len(footer_line)],
                         [content_limit,label,data_bytes],label,
                         litws,dict_bytes,1,0,[data_bytes],0,0,
                         "css-escape"]
        dec_ok=True
        try:
            btext=text
            if fmt!="no-header-footer":
                assert btext.startswith(header_line)
                btext=btext[len(header_line):]
                assert btext.endswith(footer_line)
                btext=btext[:-len(footer_line)]
            assert btext==body
            if btext:
                assert btext.endswith(eol)
                raw_lines=btext[:-len(eol)].split(eol)
            else:
                raw_lines=[]
            assert len(raw_lines)==n_lines
            for i,ln in enumerate(raw_lines):
                if fmt not in ("minimal","fourhex","fivehex","sixhex-space","direct"):
                    assert not ln.endswith(b" ")
                assert not ln.endswith(b"\t")
                if content_limit:
                    assert len(ln)<=content_limit
            joined=b"".join(raw_lines)
            assert len(joined)==content_chars
            assert not qs["error"]
            assert joined==qs["enc"]
            assert all(c<128 for c in joined)
            assert not any(ln.endswith(b"\t") for ln in raw_lines)
            assert joined==qs["enc"]
            # strict parse of consecutive escapes
            txt=joined.decode("ascii"); dec_list=[]; i=0
            while i<len(txt):
                if fmt=="uesc":
                    assert txt[i:i+2]=="\\u"; hx=txt[i+2:i+6]
                    assert len(hx)==4 and hx==hx.upper()
                    cp=int(hx,16); assert offset<=cp<=offset+255
                    dec_list.append(cp-offset); i+=6
                elif fmt=="xesc":
                    assert txt[i:i+2]=="\\x"; hx=txt[i+2:i+4]
                    assert len(hx)==2 and hx==hx.upper()
                    dec_list.append(int(hx,16)); i+=4
                elif fmt=="hent":
                    assert txt[i:i+3]=="&#x" and txt[i+6]==";"
                    hx=txt[i+3:i+6]; assert len(hx)==3 and hx==hx.upper()
                    cp=int(hx,16); assert offset<=cp<=offset+255
                    dec_list.append(cp-offset); i+=7
                elif fmt in ("minimal","fourhex","fivehex","sixhex-space"):
                    assert txt[i]=="\\"; j=txt.index(" ",i)
                    hx=txt[i+1:j]; assert hx and hx==hx.upper()
                    cp=int(hx,16); assert offset<=cp<=offset+255
                    if fmt=="minimal": assert hx==format(cp,"X")
                    elif fmt=="fourhex": assert len(hx)==4
                    elif fmt=="fivehex": assert len(hx)==5
                    else: assert len(hx)==6
                    dec_list.append(cp-offset); i=j+1
                elif fmt=="direct" and txt[i]!="\\":
                    assert 32<=ord(txt[i])<=126
                    dec_list.append(ord(txt[i])); i+=1
                else:
                    assert txt[i]=="\\",txt[i:i+8]
                    hx=txt[i+1:i+7]; assert len(hx)==6
                    if fmt=="lowercase": assert hx==hx.lower()
                    else: assert hx==hx.upper()
                    cp=int(hx,16); assert offset<=cp<=offset+255
                    dec_list.append(cp-offset); i+=7
            dec_enc=bytes(dec_list)
            assert dec_enc==raw_for_enc
            re_body,re_qs=_uesc_body(dec_enc)
            assert re_body==body
            assert re_qs["literal_chars"]==literal_chars
            assert re_qs["escaped_triplets"]==escaped_triplets
            assert (re_qs["litws"],re_qs["escws"])==(litws,escws)
            assert re_qs["soft_breaks"]==soft_breaks
            assert re_qs["line_lengths"]==line_lengths
            assert re_qs["delim_positions"]==qs["delim_positions"]
            assert re_qs["term_positions"]==qs["term_positions"]
            if fmt=="check":
                assert len(dec_enc)>=4
                dec_data=dec_enc[:-4]
                assert dec_enc[-4:]==hashlib.sha256(
                    hashlib.sha256(dec_data).digest()).digest()[:4]
            else:
                dec_data=dec_enc
            assert dec_data==raw_data
            assert len(dec_data)==data_bytes
        except Exception:
            dec_ok=False
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec_ok and dec==tokens and
                        len(packed)==(N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[0,1,N,N,N,0,0,total_bytes-data_bytes,
                        data_bytes,0,N,0,0,N,0]]
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=0,
                    short_total=byte_pad_bits,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=1,block_size=4096,
                    block_sizes=[N],block_starts=[0],
                    block_headers=[total_bytes-data_bytes],
                    n_chunks=n_lines,chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([byte_pad_bits],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([total_bytes-data_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=total_bytes-data_bytes,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,padding=byte_pad_bits,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=0,end_bytes=0,record_pad=0,
                    total_bytes=total_bytes,chksum=escaped_triplets)
    def _js_encode(tokens,fmt="primary",
                   container_excluded=False,
                   header_footer_excluded=False,
                   padding_excluded=False,
                   crlfs_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
            raw_data=bytes(index[t]&255 for t in tokens)
        elif data_mode=="utf8":
            raw_data=b"".join(t.encode()+b"\n" for t in tokens)
            data_bytes=len(raw_data); data_bits=8*data_bytes
            dict_bytes=0
        elif data_mode=="dict":
            dict_raw=b"".join(a.encode()+b"\n" for a in alpha)
            dict_bytes=len(dict_raw)
            raw_data=dict_raw+bytes(packed)
            data_bytes=len(raw_data); data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0; raw_data=bytes(packed)
        byte_pad_bits=data_bytes*8-data_bits
        content_limit=64; label="IDENTIFIERS"
        if fmt=="line76": content_limit=76
        elif fmt=="line72": content_limit=72
        elif fmt=="nowrap": content_limit=0
        elif fmt=="escape-boundary": content_limit=63
        elif fmt=="longlabel": label="IDENTIFIERS DATA"
        eol=b"\n" if fmt=="lf" else b"\r\n"
        header_line=("-----BEGIN %s-----"%label).encode()+eol
        footer_line=("-----END %s-----"%label).encode()+eol
        header_eol=len(eol); footer_eol=len(eol)
        raw_for_enc=raw_data
        checksum_bytes=0
        if fmt=="check":
            raw_for_enc=raw_data+hashlib.sha256(
                hashlib.sha256(raw_data).digest()).digest()[:4]
            checksum_bytes=4
        # RFC 2152 UTF-7, pinned rendering: map each
        # data byte b to code point U+0100+b (all
        # non-direct, labelled byte-to-codepoint map),
        # encode with stdlib utf-7 codec (shifted
        # sequences '+' + modified base64 UTF-16BE +
        # '-' terminator where codec emits it), body
        # wrapped exactly 64 chars/line except last,
        # CRLF lines, final CRLF.
        offset=256
        if fmt=="offset200": offset=512
        elif fmt=="xesc": offset=0
        def _uesc_body(data):
            # Pinned PEM-style Unicode-escape rendering:
            # byte b -> U+0100+b -> exactly 6 ASCII chars
            # backslash,u,4 uppercase hex; no separators;
            # wrap exactly 64 chars/line (may split escape).
            toks=[]; literal=0; escapes=0; backslash=0
            marker=0; hexvals=[]; lead0=0
            for byte in data:
                if fmt=="lowercase":
                    tok="\\u{%03x}"%(offset+byte)
                elif fmt=="leadzero":
                    tok="\\u{0%03X}"%(offset+byte)
                elif fmt=="uesc":
                    tok="\\u%04X"%(offset+byte)
                elif fmt=="css":
                    tok="\\%06X"%(offset+byte)
                elif fmt=="hent":
                    tok="&#x%03X;"%(offset+byte)
                elif fmt=="xesc":
                    tok="\\x%02X"%byte
                elif fmt=="octal":
                    tok="\\%03o"%byte
                elif fmt=="direct":
                    if 32<=byte<=126 and byte!=92:
                        tok=chr(byte); literal+=1; toks.append(tok); continue
                    tok="\\u{%03X}"%(offset+byte)
                else:
                    tok="\\u{%03X}"%(offset+byte)
                escapes+=1; toks.append(tok)
                if tok.startswith("&#x"):
                    hx=tok[3:-1]
                elif tok.startswith("\\u{"):
                    hx=tok[3:-1]
                elif tok.startswith("\\u") or tok.startswith("\\x"):
                    hx=tok[2:]
                elif tok.startswith("\\"):
                    hx=tok[1:]
                else:
                    hx=""
                if hx:
                    if fmt=="octal":
                        hexvals.extend(int(c,8) for c in hx)
                    else:
                        hexvals.extend(int(c,16) for c in hx)
                    if hx[0]=="1": lead0+=1
            enc="".join(toks).encode("ascii")
            if fmt=="escape-boundary":
                contents=[]; cur=b""
                for tok in toks:
                    tb=tok.encode("ascii")
                    if cur and len(cur)+len(tb)>63:
                        contents.append(cur); cur=b""
                    cur+=tb
                if cur: contents.append(cur)
            elif content_limit:
                contents=[enc[i:i+content_limit]
                          for i in range(0,len(enc),content_limit)]
            else:
                contents=[enc] if enc else []
            body=b"".join(c+eol for c in contents)
            backslash=enc.count(b"\\"); marker=lead0
            hexdist=[hexvals.count(v) for v in range(16)]
            stats=dict(
                literal_chars=literal,
                escaped_triplets=escapes,
                litws=backslash,
                escws=marker,
                content_chars=sum(len(c) for c in contents),
                n_lines=len(contents),
                soft_breaks=max(0,len(contents)-1),
                line_lengths=[len(c) for c in contents],
                contents=contents,
                delim_positions=hexdist,
                term_positions=[len(hexvals)],
                error="",enc=enc)
            return body,stats
        body,qs=_uesc_body(raw_for_enc)
        literal_chars=qs["literal_chars"]
        escaped_triplets=qs["escaped_triplets"]
        litws=qs["litws"]; escws=qs["escws"]
        content_chars=qs["content_chars"]
        n_lines=qs["n_lines"]; soft_breaks=qs["soft_breaks"]
        line_lengths=qs["line_lengths"]
        max_line=max(line_lengths) if line_lengths else 0
        mean_line=(r(sum(line_lengths)/len(line_lengths))
                   if line_lengths else 0.0)
        body_ending_bytes=(n_lines*len(eol)
                           if n_lines else 0)
        encoded_total=content_chars
        groups=len(raw_for_enc)
        padding_chars=escaped_triplets
        if fmt=="no-header-footer":
            text=body
        else:
            text=header_line+body+footer_line
        total_bytes=len(text)
        if header_footer_excluded:
            total_bytes-=(len(header_line)+len(footer_line))
        if crlfs_excluded:
            total_bytes-=(body_ending_bytes+
                          header_eol+footer_eol)
        B=8*total_bytes
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        payload=data_bits; header=B-payload
        control_total=B-8*data_bytes
        if container_excluded: control_total=0
        split=[len(header_line)-header_eol,header_eol,
               literal_chars,escaped_triplets,content_chars,
               content_limit,body_ending_bytes,
               len(footer_line)-footer_eol,footer_eol,
               len(text),n_lines,data_bytes,data_bits,
               byte_pad_bits,soft_breaks,groups]
        header_fields=[content_limit,label,len(header_line),
                       len(footer_line),content_chars,
                       escaped_triplets,n_lines,data_bytes,
                       len(text),literal_chars,litws,escws,
                       soft_breaks,max_line,mean_line,
                       (len(eol) if n_lines else 0),
                       checksum_bytes,line_lengths,
                       qs["delim_positions"],offset,
                       [qs["term_positions"],qs["error"]]]
        container_bytes=[split,header_fields,data_bytes,
                         total_bytes,n_lines,content_chars,
                         escaped_triplets,byte_pad_bits,data_bits,
                         1,[len(header_line),len(body),
                            len(footer_line)],
                         [content_limit,label,data_bytes],label,
                         litws,dict_bytes,1,0,[data_bytes],0,0,
                         "js-escape"]
        dec_ok=True
        try:
            btext=text
            if fmt!="no-header-footer":
                assert btext.startswith(header_line)
                btext=btext[len(header_line):]
                assert btext.endswith(footer_line)
                btext=btext[:-len(footer_line)]
            assert btext==body
            if btext:
                assert btext.endswith(eol)
                raw_lines=btext[:-len(eol)].split(eol)
            else:
                raw_lines=[]
            assert len(raw_lines)==n_lines
            for i,ln in enumerate(raw_lines):
                if fmt!="direct":
                    assert not ln.endswith(b" ")
                assert not ln.endswith(b"\t")
                if content_limit:
                    assert len(ln)<=content_limit
            joined=b"".join(raw_lines)
            assert len(joined)==content_chars
            assert not qs["error"]
            assert joined==qs["enc"]
            assert all(c<128 for c in joined)
            assert not any(ln.endswith(b"\t") for ln in raw_lines)
            assert joined==qs["enc"]
            # strict parse of consecutive escapes
            txt=joined.decode("ascii"); dec_list=[]; i=0
            while i<len(txt):
                if fmt=="uesc":
                    assert txt[i:i+2]=="\\u"; hx=txt[i+2:i+6]
                    assert len(hx)==4 and hx==hx.upper()
                    cp=int(hx,16); assert offset<=cp<=offset+255
                    dec_list.append(cp-offset); i+=6
                elif fmt=="xesc":
                    assert txt[i:i+2]=="\\x"; hx=txt[i+2:i+4]
                    assert len(hx)==2 and hx==hx.upper()
                    dec_list.append(int(hx,16)); i+=4
                elif fmt=="octal":
                    assert txt[i]=="\\"; od=txt[i+1:i+4]
                    assert len(od)==3 and all(c in "01234567" for c in od)
                    dec_list.append(int(od,8)); i+=4
                elif fmt=="hent":
                    assert txt[i:i+3]=="&#x" and txt[i+6]==";"
                    hx=txt[i+3:i+6]; assert len(hx)==3 and hx==hx.upper()
                    cp=int(hx,16); assert offset<=cp<=offset+255
                    dec_list.append(cp-offset); i+=7
                elif fmt=="css":
                    assert txt[i]=="\\"; hx=txt[i+1:i+7]
                    assert len(hx)==6 and hx==hx.upper()
                    cp=int(hx,16); assert offset<=cp<=offset+255
                    dec_list.append(cp-offset); i+=7
                elif fmt=="leadzero":
                    assert txt[i:i+4]=="\\u{0" and txt[i+7]=="}"
                    hx=txt[i+4:i+7]; assert len(hx)==3 and hx==hx.upper()
                    cp=int(hx,16); assert offset<=cp<=offset+255
                    dec_list.append(cp-offset); i+=8
                elif fmt=="direct" and txt[i]!="\\":
                    assert 32<=ord(txt[i])<=126
                    dec_list.append(ord(txt[i])); i+=1
                else:
                    assert txt[i:i+3]=="\\u{",txt[i:i+8]
                    assert txt[i+6]=="}"
                    hx=txt[i+3:i+6]; assert len(hx)==3
                    if fmt=="lowercase": assert hx==hx.lower()
                    else: assert hx==hx.upper()
                    assert hx[0]!="0"
                    cp=int(hx,16); assert offset<=cp<=offset+255
                    dec_list.append(cp-offset); i+=7
            dec_enc=bytes(dec_list)
            assert dec_enc==raw_for_enc
            re_body,re_qs=_uesc_body(dec_enc)
            assert re_body==body
            assert re_qs["literal_chars"]==literal_chars
            assert re_qs["escaped_triplets"]==escaped_triplets
            assert (re_qs["litws"],re_qs["escws"])==(litws,escws)
            assert re_qs["soft_breaks"]==soft_breaks
            assert re_qs["line_lengths"]==line_lengths
            assert re_qs["delim_positions"]==qs["delim_positions"]
            assert re_qs["term_positions"]==qs["term_positions"]
            if fmt=="check":
                assert len(dec_enc)>=4
                dec_data=dec_enc[:-4]
                assert dec_enc[-4:]==hashlib.sha256(
                    hashlib.sha256(dec_data).digest()).digest()[:4]
            else:
                dec_data=dec_enc
            assert dec_data==raw_data
            assert len(dec_data)==data_bytes
        except Exception:
            dec_ok=False
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec_ok and dec==tokens and
                        len(packed)==(N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[0,1,N,N,N,0,0,total_bytes-data_bytes,
                        data_bytes,0,N,0,0,N,0]]
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=0,
                    short_total=byte_pad_bits,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=1,block_size=4096,
                    block_sizes=[N],block_starts=[0],
                    block_headers=[total_bytes-data_bytes],
                    n_chunks=n_lines,chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([byte_pad_bits],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([total_bytes-data_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=total_bytes-data_bytes,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,padding=byte_pad_bits,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=0,end_bytes=0,record_pad=0,
                    total_bytes=total_bytes,chksum=escaped_triplets)
    def _regex_encode(tokens,fmt="primary",
                   container_excluded=False,
                   header_footer_excluded=False,
                   padding_excluded=False,
                   crlfs_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
            raw_data=bytes(index[t]&255 for t in tokens)
        elif data_mode=="utf8":
            raw_data=b"".join(t.encode()+b"\n" for t in tokens)
            data_bytes=len(raw_data); data_bits=8*data_bytes
            dict_bytes=0
        elif data_mode=="dict":
            dict_raw=b"".join(a.encode()+b"\n" for a in alpha)
            dict_bytes=len(dict_raw)
            raw_data=dict_raw+bytes(packed)
            data_bytes=len(raw_data); data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0; raw_data=bytes(packed)
        byte_pad_bits=data_bytes*8-data_bits
        content_limit=64; label="IDENTIFIERS"
        if fmt=="line76": content_limit=76
        elif fmt=="line72": content_limit=72
        elif fmt=="nowrap": content_limit=0
        elif fmt=="escape-boundary": content_limit=63
        elif fmt=="longlabel": label="IDENTIFIERS DATA"
        eol=b"\n" if fmt=="lf" else b"\r\n"
        header_line=("-----BEGIN %s-----"%label).encode()+eol
        footer_line=("-----END %s-----"%label).encode()+eol
        header_eol=len(eol); footer_eol=len(eol)
        raw_for_enc=raw_data
        checksum_bytes=0
        if fmt=="check":
            raw_for_enc=raw_data+hashlib.sha256(
                hashlib.sha256(raw_data).digest()).digest()[:4]
            checksum_bytes=4
        # RFC 2152 UTF-7, pinned rendering: map each
        # data byte b to code point U+0100+b (all
        # non-direct, labelled byte-to-codepoint map),
        # encode with stdlib utf-7 codec (shifted
        # sequences '+' + modified base64 UTF-16BE +
        # '-' terminator where codec emits it), body
        # wrapped exactly 64 chars/line except last,
        # CRLF lines, final CRLF.
        offset=256
        if fmt=="offset200": offset=512
        elif fmt=="xesc": offset=0
        def _uesc_body(data):
            # Pinned PEM-style Unicode-escape rendering:
            # byte b -> U+0100+b -> exactly 6 ASCII chars
            # backslash,u,4 uppercase hex; no separators;
            # wrap exactly 64 chars/line (may split escape).
            toks=[]; literal=0; escapes=0; backslash=0
            marker=0; hexvals=[]; lead0=0
            for byte in data:
                if fmt=="lowercase":
                    tok="\\x{%03x}"%(offset+byte)
                elif fmt=="leadzero":
                    tok="\\x{0%03X}"%(offset+byte)
                elif fmt=="js":
                    tok="\\u{%03X}"%(offset+byte)
                elif fmt=="uesc":
                    tok="\\u%04X"%(offset+byte)
                elif fmt=="css":
                    tok="\\%06X"%(offset+byte)
                elif fmt=="hent":
                    tok="&#x%03X;"%(offset+byte)
                elif fmt=="xesc":
                    tok="\\x%02X"%byte
                elif fmt=="octal":
                    tok="\\%03o"%byte
                elif fmt=="direct":
                    if 32<=byte<=126 and byte!=92:
                        tok=chr(byte); literal+=1; toks.append(tok); continue
                    tok="\\x{%03X}"%(offset+byte)
                else:
                    tok="\\x{%03X}"%(offset+byte)
                escapes+=1; toks.append(tok)
                if tok.startswith("&#x"):
                    hx=tok[3:-1]
                elif tok.startswith("\\u{") or tok.startswith("\\x{"):
                    hx=tok[3:-1]
                elif tok.startswith("\\u") or tok.startswith("\\x"):
                    hx=tok[2:]
                elif tok.startswith("\\"):
                    hx=tok[1:]
                else:
                    hx=""
                if hx:
                    if fmt=="octal":
                        hexvals.extend(int(c,8) for c in hx)
                    else:
                        hexvals.extend(int(c,16) for c in hx)
                    if hx[0]=="1": lead0+=1
            enc="".join(toks).encode("ascii")
            if fmt=="escape-boundary":
                contents=[]; cur=b""
                for tok in toks:
                    tb=tok.encode("ascii")
                    if cur and len(cur)+len(tb)>63:
                        contents.append(cur); cur=b""
                    cur+=tb
                if cur: contents.append(cur)
            elif content_limit:
                contents=[enc[i:i+content_limit]
                          for i in range(0,len(enc),content_limit)]
            else:
                contents=[enc] if enc else []
            body=b"".join(c+eol for c in contents)
            backslash=enc.count(b"\\"); marker=lead0
            hexdist=[hexvals.count(v) for v in range(16)]
            stats=dict(
                literal_chars=literal,
                escaped_triplets=escapes,
                litws=backslash,
                escws=marker,
                content_chars=sum(len(c) for c in contents),
                n_lines=len(contents),
                soft_breaks=max(0,len(contents)-1),
                line_lengths=[len(c) for c in contents],
                contents=contents,
                delim_positions=hexdist,
                term_positions=[len(hexvals)],
                error="",enc=enc)
            return body,stats
        body,qs=_uesc_body(raw_for_enc)
        literal_chars=qs["literal_chars"]
        escaped_triplets=qs["escaped_triplets"]
        litws=qs["litws"]; escws=qs["escws"]
        content_chars=qs["content_chars"]
        n_lines=qs["n_lines"]; soft_breaks=qs["soft_breaks"]
        line_lengths=qs["line_lengths"]
        max_line=max(line_lengths) if line_lengths else 0
        mean_line=(r(sum(line_lengths)/len(line_lengths))
                   if line_lengths else 0.0)
        body_ending_bytes=(n_lines*len(eol)
                           if n_lines else 0)
        encoded_total=content_chars
        groups=len(raw_for_enc)
        padding_chars=escaped_triplets
        if fmt=="no-header-footer":
            text=body
        else:
            text=header_line+body+footer_line
        total_bytes=len(text)
        if header_footer_excluded:
            total_bytes-=(len(header_line)+len(footer_line))
        if crlfs_excluded:
            total_bytes-=(body_ending_bytes+
                          header_eol+footer_eol)
        B=8*total_bytes
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        payload=data_bits; header=B-payload
        control_total=B-8*data_bytes
        if container_excluded: control_total=0
        split=[len(header_line)-header_eol,header_eol,
               literal_chars,escaped_triplets,content_chars,
               content_limit,body_ending_bytes,
               len(footer_line)-footer_eol,footer_eol,
               len(text),n_lines,data_bytes,data_bits,
               byte_pad_bits,soft_breaks,groups]
        header_fields=[content_limit,label,len(header_line),
                       len(footer_line),content_chars,
                       escaped_triplets,n_lines,data_bytes,
                       len(text),literal_chars,litws,escws,
                       soft_breaks,max_line,mean_line,
                       (len(eol) if n_lines else 0),
                       checksum_bytes,line_lengths,
                       qs["delim_positions"],offset,
                       [qs["term_positions"],qs["error"]]]
        container_bytes=[split,header_fields,data_bytes,
                         total_bytes,n_lines,content_chars,
                         escaped_triplets,byte_pad_bits,data_bits,
                         1,[len(header_line),len(body),
                            len(footer_line)],
                         [content_limit,label,data_bytes],label,
                         litws,dict_bytes,1,0,[data_bytes],0,0,
                         "regex-escape"]
        dec_ok=True
        try:
            btext=text
            if fmt!="no-header-footer":
                assert btext.startswith(header_line)
                btext=btext[len(header_line):]
                assert btext.endswith(footer_line)
                btext=btext[:-len(footer_line)]
            assert btext==body
            if btext:
                assert btext.endswith(eol)
                raw_lines=btext[:-len(eol)].split(eol)
            else:
                raw_lines=[]
            assert len(raw_lines)==n_lines
            for i,ln in enumerate(raw_lines):
                if fmt!="direct":
                    assert not ln.endswith(b" ")
                assert not ln.endswith(b"\t")
                if content_limit:
                    assert len(ln)<=content_limit
            joined=b"".join(raw_lines)
            assert len(joined)==content_chars
            assert not qs["error"]
            assert joined==qs["enc"]
            assert all(c<128 for c in joined)
            assert not any(ln.endswith(b"\t") for ln in raw_lines)
            assert joined==qs["enc"]
            # strict parse of consecutive escapes
            txt=joined.decode("ascii"); dec_list=[]; i=0
            while i<len(txt):
                if fmt=="js":
                    assert txt[i:i+3]=="\\u{" and txt[i+6]=="}"
                    hx=txt[i+3:i+6]
                    assert len(hx)==3 and hx==hx.upper() and hx[0]!="0"
                    cp=int(hx,16); assert offset<=cp<=offset+255
                    dec_list.append(cp-offset); i+=7
                elif fmt=="uesc":
                    assert txt[i:i+2]=="\\u"; hx=txt[i+2:i+6]
                    assert len(hx)==4 and hx==hx.upper()
                    cp=int(hx,16); assert offset<=cp<=offset+255
                    dec_list.append(cp-offset); i+=6
                elif fmt=="xesc":
                    assert txt[i:i+2]=="\\x"; hx=txt[i+2:i+4]
                    assert len(hx)==2 and hx==hx.upper()
                    dec_list.append(int(hx,16)); i+=4
                elif fmt=="octal":
                    assert txt[i]=="\\"; od=txt[i+1:i+4]
                    assert len(od)==3 and all(c in "01234567" for c in od)
                    dec_list.append(int(od,8)); i+=4
                elif fmt=="hent":
                    assert txt[i:i+3]=="&#x" and txt[i+6]==";"
                    hx=txt[i+3:i+6]; assert len(hx)==3 and hx==hx.upper()
                    cp=int(hx,16); assert offset<=cp<=offset+255
                    dec_list.append(cp-offset); i+=7
                elif fmt=="css":
                    assert txt[i]=="\\"; hx=txt[i+1:i+7]
                    assert len(hx)==6 and hx==hx.upper()
                    cp=int(hx,16); assert offset<=cp<=offset+255
                    dec_list.append(cp-offset); i+=7
                elif fmt=="leadzero":
                    assert txt[i:i+4]=="\\x{0" and txt[i+7]=="}"
                    hx=txt[i+4:i+7]; assert len(hx)==3 and hx==hx.upper()
                    cp=int(hx,16); assert offset<=cp<=offset+255
                    dec_list.append(cp-offset); i+=8
                elif fmt=="direct" and txt[i]!="\\":
                    assert 32<=ord(txt[i])<=126
                    dec_list.append(ord(txt[i])); i+=1
                else:
                    assert txt[i:i+3]=="\\x{",txt[i:i+8]
                    assert txt[i+6]=="}"
                    hx=txt[i+3:i+6]; assert len(hx)==3
                    if fmt=="lowercase": assert hx==hx.lower()
                    else: assert hx==hx.upper()
                    assert hx[0]!="0"
                    cp=int(hx,16); assert offset<=cp<=offset+255
                    dec_list.append(cp-offset); i+=7
            dec_enc=bytes(dec_list)
            assert dec_enc==raw_for_enc
            re_body,re_qs=_uesc_body(dec_enc)
            assert re_body==body
            assert re_qs["literal_chars"]==literal_chars
            assert re_qs["escaped_triplets"]==escaped_triplets
            assert (re_qs["litws"],re_qs["escws"])==(litws,escws)
            assert re_qs["soft_breaks"]==soft_breaks
            assert re_qs["line_lengths"]==line_lengths
            assert re_qs["delim_positions"]==qs["delim_positions"]
            assert re_qs["term_positions"]==qs["term_positions"]
            if fmt=="check":
                assert len(dec_enc)>=4
                dec_data=dec_enc[:-4]
                assert dec_enc[-4:]==hashlib.sha256(
                    hashlib.sha256(dec_data).digest()).digest()[:4]
            else:
                dec_data=dec_enc
            assert dec_data==raw_data
            assert len(dec_data)==data_bytes
        except Exception:
            dec_ok=False
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec_ok and dec==tokens and
                        len(packed)==(N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[0,1,N,N,N,0,0,total_bytes-data_bytes,
                        data_bytes,0,N,0,0,N,0]]
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=0,
                    short_total=byte_pad_bits,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=1,block_size=4096,
                    block_sizes=[N],block_starts=[0],
                    block_headers=[total_bytes-data_bytes],
                    n_chunks=n_lines,chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([byte_pad_bits],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([total_bytes-data_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=total_bytes-data_bytes,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,padding=byte_pad_bits,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=0,end_bytes=0,record_pad=0,
                    total_bytes=total_bytes,chksum=escaped_triplets)
    def _shell_encode(tokens,fmt="primary",
                   container_excluded=False,
                   header_footer_excluded=False,
                   padding_excluded=False,
                   crlfs_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
            raw_data=bytes(index[t]&255 for t in tokens)
        elif data_mode=="utf8":
            raw_data=b"".join(t.encode()+b"\n" for t in tokens)
            data_bytes=len(raw_data); data_bits=8*data_bytes
            dict_bytes=0
        elif data_mode=="dict":
            dict_raw=b"".join(a.encode()+b"\n" for a in alpha)
            dict_bytes=len(dict_raw)
            raw_data=dict_raw+bytes(packed)
            data_bytes=len(raw_data); data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0; raw_data=bytes(packed)
        byte_pad_bits=data_bytes*8-data_bits
        content_limit=64; label="IDENTIFIERS"
        if fmt=="line76": content_limit=76
        elif fmt=="line72": content_limit=72
        elif fmt=="nowrap": content_limit=0
        elif fmt=="escape-boundary": content_limit=63
        elif fmt=="longlabel": label="IDENTIFIERS DATA"
        eol=b"\n" if fmt=="lf" else b"\r\n"
        header_line=("-----BEGIN %s-----"%label).encode()+eol
        footer_line=("-----END %s-----"%label).encode()+eol
        header_eol=len(eol); footer_eol=len(eol)
        raw_for_enc=raw_data
        checksum_bytes=0
        if fmt=="check":
            raw_for_enc=raw_data+hashlib.sha256(
                hashlib.sha256(raw_data).digest()).digest()[:4]
            checksum_bytes=4
        # RFC 2152 UTF-7, pinned rendering: map each
        # data byte b to code point U+0100+b (all
        # non-direct, labelled byte-to-codepoint map),
        # encode with stdlib utf-7 codec (shifted
        # sequences '+' + modified base64 UTF-16BE +
        # '-' terminator where codec emits it), body
        # wrapped exactly 64 chars/line except last,
        # CRLF lines, final CRLF.
        offset=256
        if fmt=="offset200": offset=512
        elif fmt=="xesc": offset=0
        def _uesc_body(data):
            # Pinned PEM-style Unicode-escape rendering:
            # byte b -> U+0100+b -> exactly 6 ASCII chars
            # backslash,u,4 uppercase hex; no separators;
            # wrap exactly 64 chars/line (may split escape).
            toks=[]; literal=0; escapes=0; backslash=0
            marker=0; hexvals=[]; lead0=0
            for byte in data:
                if fmt=="lowercase":
                    tok="$'\\u%04x'"%(offset+byte)
                elif fmt=="bare":
                    tok="\\u%04X"%(offset+byte)
                elif fmt=="octalansi":
                    tok="$'\\%03o'"%byte
                elif fmt=="hexansi":
                    tok="$'\\x%02X'"%byte
                elif fmt=="regex":
                    tok="\\x{%03X}"%(offset+byte)
                elif fmt=="js":
                    tok="\\u{%03X}"%(offset+byte)
                elif fmt=="uesc":
                    tok="\\u%04X"%(offset+byte)
                elif fmt=="css":
                    tok="\\%06X"%(offset+byte)
                elif fmt=="hent":
                    tok="&#x%03X;"%(offset+byte)
                elif fmt=="xesc":
                    tok="\\x%02X"%byte
                elif fmt=="octal":
                    tok="\\%03o"%byte
                elif fmt=="direct":
                    if 32<=byte<=126 and byte not in (36,39,92):
                        tok=chr(byte); literal+=1; toks.append(tok); continue
                    tok="$'\\u%04X'"%(offset+byte)
                else:
                    tok="$'\\u%04X'"%(offset+byte)
                escapes+=1; toks.append(tok)
                if tok.startswith("&#x"):
                    hx=tok[3:-1]
                elif tok.startswith("$'\\u"):
                    hx=tok[4:-1]
                elif tok.startswith("$'\\x"):
                    hx=tok[4:-1]
                elif tok.startswith("$'\\"):
                    hx=tok[3:-1]
                elif tok.startswith("\\u{") or tok.startswith("\\x{"):
                    hx=tok[3:-1]
                elif tok.startswith("\\u") or tok.startswith("\\x"):
                    hx=tok[2:]
                elif tok.startswith("\\"):
                    hx=tok[1:]
                else:
                    hx=""
                if hx:
                    if fmt in ("octal","octalansi"):
                        hexvals.extend(int(c,8) for c in hx)
                    else:
                        hexvals.extend(int(c,16) for c in hx)
                    if hx[0]=="0": lead0+=1
            enc="".join(toks).encode("ascii")
            if fmt=="escape-boundary":
                contents=[]; cur=b""
                for tok in toks:
                    tb=tok.encode("ascii")
                    if cur and len(cur)+len(tb)>63:
                        contents.append(cur); cur=b""
                    cur+=tb
                if cur: contents.append(cur)
            elif content_limit:
                contents=[enc[i:i+content_limit]
                          for i in range(0,len(enc),content_limit)]
            else:
                contents=[enc] if enc else []
            body=b"".join(c+eol for c in contents)
            backslash=enc.count(b"\\"); marker=lead0
            hexdist=[hexvals.count(v) for v in range(16)]
            stats=dict(
                literal_chars=literal,
                escaped_triplets=escapes,
                litws=backslash,
                escws=marker,
                content_chars=sum(len(c) for c in contents),
                n_lines=len(contents),
                soft_breaks=max(0,len(contents)-1),
                line_lengths=[len(c) for c in contents],
                contents=contents,
                delim_positions=hexdist,
                term_positions=[len(hexvals)],
                error="",enc=enc)
            return body,stats
        body,qs=_uesc_body(raw_for_enc)
        literal_chars=qs["literal_chars"]
        escaped_triplets=qs["escaped_triplets"]
        litws=qs["litws"]; escws=qs["escws"]
        content_chars=qs["content_chars"]
        n_lines=qs["n_lines"]; soft_breaks=qs["soft_breaks"]
        line_lengths=qs["line_lengths"]
        max_line=max(line_lengths) if line_lengths else 0
        mean_line=(r(sum(line_lengths)/len(line_lengths))
                   if line_lengths else 0.0)
        body_ending_bytes=(n_lines*len(eol)
                           if n_lines else 0)
        encoded_total=content_chars
        groups=len(raw_for_enc)
        padding_chars=escaped_triplets
        if fmt=="no-header-footer":
            text=body
        else:
            text=header_line+body+footer_line
        total_bytes=len(text)
        if header_footer_excluded:
            total_bytes-=(len(header_line)+len(footer_line))
        if crlfs_excluded:
            total_bytes-=(body_ending_bytes+
                          header_eol+footer_eol)
        B=8*total_bytes
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        payload=data_bits; header=B-payload
        control_total=B-8*data_bytes
        if container_excluded: control_total=0
        split=[len(header_line)-header_eol,header_eol,
               literal_chars,escaped_triplets,content_chars,
               content_limit,body_ending_bytes,
               len(footer_line)-footer_eol,footer_eol,
               len(text),n_lines,data_bytes,data_bits,
               byte_pad_bits,soft_breaks,groups]
        header_fields=[content_limit,label,len(header_line),
                       len(footer_line),content_chars,
                       escaped_triplets,n_lines,data_bytes,
                       len(text),literal_chars,litws,escws,
                       soft_breaks,max_line,mean_line,
                       (len(eol) if n_lines else 0),
                       checksum_bytes,line_lengths,
                       qs["delim_positions"],offset,
                       [qs["term_positions"],qs["error"]]]
        container_bytes=[split,header_fields,data_bytes,
                         total_bytes,n_lines,content_chars,
                         escaped_triplets,byte_pad_bits,data_bits,
                         1,[len(header_line),len(body),
                            len(footer_line)],
                         [content_limit,label,data_bytes],label,
                         litws,dict_bytes,1,0,[data_bytes],0,0,
                         "shell-escape"]
        dec_ok=True
        try:
            btext=text
            if fmt!="no-header-footer":
                assert btext.startswith(header_line)
                btext=btext[len(header_line):]
                assert btext.endswith(footer_line)
                btext=btext[:-len(footer_line)]
            assert btext==body
            if btext:
                assert btext.endswith(eol)
                raw_lines=btext[:-len(eol)].split(eol)
            else:
                raw_lines=[]
            assert len(raw_lines)==n_lines
            for i,ln in enumerate(raw_lines):
                if fmt!="direct":
                    assert not ln.endswith(b" ")
                assert not ln.endswith(b"\t")
                if content_limit:
                    assert len(ln)<=content_limit
            joined=b"".join(raw_lines)
            assert len(joined)==content_chars
            assert not qs["error"]
            assert joined==qs["enc"]
            assert all(c<128 for c in joined)
            assert not any(ln.endswith(b"\t") for ln in raw_lines)
            assert joined==qs["enc"]
            # strict parse of consecutive escapes
            txt=joined.decode("ascii"); dec_list=[]; i=0
            while i<len(txt):
                if fmt in ("primary","lowercase","offset200","check","line76","line72","nowrap","escape-boundary","longlabel","lf","no-header-footer"):
                    assert txt[i:i+4]=="$'\\u" and txt[i+8]=="'",txt[i:i+10]
                    hx=txt[i+4:i+8]
                    assert len(hx)==4 and (hx==hx.lower() if fmt=="lowercase" else hx==hx.upper())
                    cp=int(hx,16); assert offset<=cp<=offset+255
                    dec_list.append(cp-offset); i+=9
                elif fmt=="bare":
                    assert txt[i:i+2]=="\\u"; hx=txt[i+2:i+6]
                    assert len(hx)==4 and hx==hx.upper()
                    cp=int(hx,16); assert offset<=cp<=offset+255
                    dec_list.append(cp-offset); i+=6
                elif fmt=="octalansi":
                    assert txt[i:i+3]=="$'\\" and txt[i+6]=="'"; od=txt[i+3:i+6]
                    assert len(od)==3 and all(c in "01234567" for c in od)
                    dec_list.append(int(od,8)); i+=7
                elif fmt=="hexansi":
                    assert txt[i:i+4]=="$'\\x" and txt[i+6]=="'"; hx=txt[i+4:i+6]
                    assert len(hx)==2 and hx==hx.upper()
                    dec_list.append(int(hx,16)); i+=7
                elif fmt=="regex":
                    assert txt[i:i+3]=="\\x{" and txt[i+6]=="}"
                    hx=txt[i+3:i+6]; assert len(hx)==3 and hx==hx.upper()
                    cp=int(hx,16); assert offset<=cp<=offset+255
                    dec_list.append(cp-offset); i+=7
                elif fmt=="js":
                    assert txt[i:i+3]=="\\u{" and txt[i+6]=="}"
                    hx=txt[i+3:i+6]
                    assert len(hx)==3 and hx==hx.upper() and hx[0]!="0"
                    cp=int(hx,16); assert offset<=cp<=offset+255
                    dec_list.append(cp-offset); i+=7
                elif fmt=="uesc":
                    assert txt[i:i+2]=="\\u"; hx=txt[i+2:i+6]
                    assert len(hx)==4 and hx==hx.upper()
                    cp=int(hx,16); assert offset<=cp<=offset+255
                    dec_list.append(cp-offset); i+=6
                elif fmt=="xesc":
                    assert txt[i:i+2]=="\\x"; hx=txt[i+2:i+4]
                    assert len(hx)==2 and hx==hx.upper()
                    dec_list.append(int(hx,16)); i+=4
                elif fmt=="octal":
                    assert txt[i]=="\\"; od=txt[i+1:i+4]
                    assert len(od)==3 and all(c in "01234567" for c in od)
                    dec_list.append(int(od,8)); i+=4
                elif fmt=="hent":
                    assert txt[i:i+3]=="&#x" and txt[i+6]==";"
                    hx=txt[i+3:i+6]; assert len(hx)==3 and hx==hx.upper()
                    cp=int(hx,16); assert offset<=cp<=offset+255
                    dec_list.append(cp-offset); i+=7
                elif fmt=="css":
                    assert txt[i]=="\\"; hx=txt[i+1:i+7]
                    assert len(hx)==6 and hx==hx.upper()
                    cp=int(hx,16); assert offset<=cp<=offset+255
                    dec_list.append(cp-offset); i+=7
                elif fmt=="leadzero":
                    assert txt[i:i+4]=="\\x{0" and txt[i+7]=="}"
                    hx=txt[i+4:i+7]; assert len(hx)==3 and hx==hx.upper()
                    cp=int(hx,16); assert offset<=cp<=offset+255
                    dec_list.append(cp-offset); i+=8
                elif fmt=="direct" and txt[i]!="$":
                    assert 32<=ord(txt[i])<=126 and txt[i] not in "'\\"
                    dec_list.append(ord(txt[i])); i+=1
                else:
                    assert txt[i:i+4]=="$'\\u" and txt[i+8]=="'",txt[i:i+10]
                    hx=txt[i+4:i+8]; assert len(hx)==4 and hx==hx.upper()
                    cp=int(hx,16); assert offset<=cp<=offset+255
                    dec_list.append(cp-offset); i+=9
            dec_enc=bytes(dec_list)
            assert dec_enc==raw_for_enc
            re_body,re_qs=_uesc_body(dec_enc)
            assert re_body==body
            assert re_qs["literal_chars"]==literal_chars
            assert re_qs["escaped_triplets"]==escaped_triplets
            assert (re_qs["litws"],re_qs["escws"])==(litws,escws)
            assert re_qs["soft_breaks"]==soft_breaks
            assert re_qs["line_lengths"]==line_lengths
            assert re_qs["delim_positions"]==qs["delim_positions"]
            assert re_qs["term_positions"]==qs["term_positions"]
            if fmt=="check":
                assert len(dec_enc)>=4
                dec_data=dec_enc[:-4]
                assert dec_enc[-4:]==hashlib.sha256(
                    hashlib.sha256(dec_data).digest()).digest()[:4]
            else:
                dec_data=dec_enc
            assert dec_data==raw_data
            assert len(dec_data)==data_bytes
        except Exception:
            dec_ok=False
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec_ok and dec==tokens and
                        len(packed)==(N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[0,1,N,N,N,0,0,total_bytes-data_bytes,
                        data_bytes,0,N,0,0,N,0]]
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=0,
                    short_total=byte_pad_bits,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=1,block_size=4096,
                    block_sizes=[N],block_starts=[0],
                    block_headers=[total_bytes-data_bytes],
                    n_chunks=n_lines,chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([byte_pad_bits],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([total_bytes-data_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=total_bytes-data_bytes,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,padding=byte_pad_bits,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=0,end_bytes=0,record_pad=0,
                    total_bytes=total_bytes,chksum=escaped_triplets)
    def _octal_encode(tokens,fmt="primary",
                   container_excluded=False,
                   header_footer_excluded=False,
                   padding_excluded=False,
                   crlfs_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
            raw_data=bytes(index[t]&255 for t in tokens)
        elif data_mode=="utf8":
            raw_data=b"".join(t.encode()+b"\n" for t in tokens)
            data_bytes=len(raw_data); data_bits=8*data_bytes
            dict_bytes=0
        elif data_mode=="dict":
            dict_raw=b"".join(a.encode()+b"\n" for a in alpha)
            dict_bytes=len(dict_raw)
            raw_data=dict_raw+bytes(packed)
            data_bytes=len(raw_data); data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0; raw_data=bytes(packed)
        byte_pad_bits=data_bytes*8-data_bits
        content_limit=64; label="IDENTIFIERS"
        if fmt=="line76": content_limit=76
        elif fmt=="line72": content_limit=72
        elif fmt=="nowrap": content_limit=0
        elif fmt=="escape-boundary": content_limit=64
        elif fmt=="longlabel": label="IDENTIFIERS DATA"
        eol=b"\n" if fmt=="lf" else b"\r\n"
        header_line=("-----BEGIN %s-----"%label).encode()+eol
        footer_line=("-----END %s-----"%label).encode()+eol
        header_eol=len(eol); footer_eol=len(eol)
        raw_for_enc=raw_data
        checksum_bytes=0
        if fmt=="check":
            raw_for_enc=raw_data+hashlib.sha256(
                hashlib.sha256(raw_data).digest()).digest()[:4]
            checksum_bytes=4
        # RFC 2152 UTF-7, pinned rendering: map each
        # data byte b to code point U+0100+b (all
        # non-direct, labelled byte-to-codepoint map),
        # encode with stdlib utf-7 codec (shifted
        # sequences '+' + modified base64 UTF-16BE +
        # '-' terminator where codec emits it), body
        # wrapped exactly 64 chars/line except last,
        # CRLF lines, final CRLF.
        offset=0
        def _uesc_body(data):
            # Pinned PEM-style Unicode-escape rendering:
            # byte b -> U+0100+b -> exactly 6 ASCII chars
            # backslash,u,4 uppercase hex; no separators;
            # wrap exactly 64 chars/line (may split escape).
            toks=[]; literal=0; escapes=0; backslash=0
            marker=0; hexvals=[]; lead0=0
            for byte in data:
                if fmt=="minimal":
                    tok="\\"+format(byte,"o")
                elif fmt=="two":
                    tok="\\%02o"%byte if byte<64 else "\\%03o"%byte
                elif fmt=="shell":
                    tok="$'\\u%04X'"%(256+byte)
                elif fmt=="lowercase":
                    tok="$'\\u%04x'"%(256+byte)
                elif fmt=="bare":
                    tok="\\u%04X"%(256+byte)
                elif fmt=="octalansi":
                    tok="$'\\%03o'"%byte
                elif fmt=="hexansi":
                    tok="$'\\x%02X'"%byte
                elif fmt=="regex":
                    tok="\\x{%03X}"%(256+byte)
                elif fmt=="js":
                    tok="\\u{%03X}"%(256+byte)
                elif fmt=="uesc":
                    tok="\\u%04X"%(256+byte)
                elif fmt=="css":
                    tok="\\%06X"%(256+byte)
                elif fmt=="hent":
                    tok="&#x%03X;"%(256+byte)
                elif fmt=="xesc":
                    tok="\\x%02X"%byte
                elif fmt=="octal":
                    tok="\\%03o"%byte
                elif fmt=="direct":
                    if 32<=byte<=126 and byte!=92:
                        tok=chr(byte); literal+=1; toks.append(tok); continue
                    tok="\\%03o"%byte
                else:
                    tok="\\%03o"%byte
                escapes+=1; toks.append(tok)
                if tok.startswith("&#x"):
                    hx=tok[3:-1]
                elif tok.startswith("$'\\u"):
                    hx=tok[4:-1]
                elif tok.startswith("$'\\x"):
                    hx=tok[4:-1]
                elif tok.startswith("$'\\"):
                    hx=tok[3:-1]
                elif tok.startswith("\\u{") or tok.startswith("\\x{"):
                    hx=tok[3:-1]
                elif tok.startswith("\\u") or tok.startswith("\\x"):
                    hx=tok[2:]
                elif tok.startswith("\\"):
                    hx=tok[1:]
                else:
                    hx=""
                if hx:
                    if fmt in ("octal","octalansi","minimal","two","direct","primary","check","line76","line72","nowrap","escape-boundary","longlabel","lf","no-header-footer"):
                        hexvals.extend(int(c,8) for c in hx)
                    else:
                        hexvals.extend(int(c,16) for c in hx)
                    if hx[0]=="0": lead0+=1
            enc="".join(toks).encode("ascii")
            if fmt=="escape-boundary":
                contents=[]; cur=b""
                for tok in toks:
                    tb=tok.encode("ascii")
                    if cur and len(cur)+len(tb)>64:
                        contents.append(cur); cur=b""
                    cur+=tb
                if cur: contents.append(cur)
            elif content_limit:
                contents=[enc[i:i+content_limit]
                          for i in range(0,len(enc),content_limit)]
            else:
                contents=[enc] if enc else []
            body=b"".join(c+eol for c in contents)
            backslash=enc.count(b"\\"); marker=lead0
            hexdist=[hexvals.count(v) for v in range(8 if fmt in ("primary","minimal","two","direct","check","line76","line72","nowrap","escape-boundary","longlabel","lf","no-header-footer","octal") else 16)]
            stats=dict(
                literal_chars=literal,
                escaped_triplets=escapes,
                litws=backslash,
                escws=marker,
                content_chars=sum(len(c) for c in contents),
                n_lines=len(contents),
                soft_breaks=max(0,len(contents)-1),
                line_lengths=[len(c) for c in contents],
                contents=contents,
                delim_positions=hexdist,
                term_positions=[len(hexvals)],
                error="",enc=enc)
            return body,stats
        body,qs=_uesc_body(raw_for_enc)
        literal_chars=qs["literal_chars"]
        escaped_triplets=qs["escaped_triplets"]
        litws=qs["litws"]; escws=qs["escws"]
        content_chars=qs["content_chars"]
        n_lines=qs["n_lines"]; soft_breaks=qs["soft_breaks"]
        line_lengths=qs["line_lengths"]
        max_line=max(line_lengths) if line_lengths else 0
        mean_line=(r(sum(line_lengths)/len(line_lengths))
                   if line_lengths else 0.0)
        body_ending_bytes=(n_lines*len(eol)
                           if n_lines else 0)
        encoded_total=content_chars
        groups=len(raw_for_enc)
        padding_chars=escaped_triplets
        if fmt=="no-header-footer":
            text=body
        else:
            text=header_line+body+footer_line
        total_bytes=len(text)
        if header_footer_excluded:
            total_bytes-=(len(header_line)+len(footer_line))
        if crlfs_excluded:
            total_bytes-=(body_ending_bytes+
                          header_eol+footer_eol)
        B=8*total_bytes
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        payload=data_bits; header=B-payload
        control_total=B-8*data_bytes
        if container_excluded: control_total=0
        split=[len(header_line)-header_eol,header_eol,
               literal_chars,escaped_triplets,content_chars,
               content_limit,body_ending_bytes,
               len(footer_line)-footer_eol,footer_eol,
               len(text),n_lines,data_bytes,data_bits,
               byte_pad_bits,soft_breaks,groups]
        header_fields=[content_limit,label,len(header_line),
                       len(footer_line),content_chars,
                       escaped_triplets,n_lines,data_bytes,
                       len(text),literal_chars,litws,escws,
                       soft_breaks,max_line,mean_line,
                       (len(eol) if n_lines else 0),
                       checksum_bytes,line_lengths,
                       qs["delim_positions"],offset,
                       [qs["term_positions"],qs["error"]]]
        container_bytes=[split,header_fields,data_bytes,
                         total_bytes,n_lines,content_chars,
                         escaped_triplets,byte_pad_bits,data_bits,
                         1,[len(header_line),len(body),
                            len(footer_line)],
                         [content_limit,label,data_bytes],label,
                         litws,dict_bytes,1,0,[data_bytes],0,0,
                         "octal-escape"]
        dec_ok=True
        try:
            btext=text
            if fmt!="no-header-footer":
                assert btext.startswith(header_line)
                btext=btext[len(header_line):]
                assert btext.endswith(footer_line)
                btext=btext[:-len(footer_line)]
            assert btext==body
            if btext:
                assert btext.endswith(eol)
                raw_lines=btext[:-len(eol)].split(eol)
            else:
                raw_lines=[]
            assert len(raw_lines)==n_lines
            for i,ln in enumerate(raw_lines):
                if fmt!="direct":
                    assert not ln.endswith(b" ")
                assert not ln.endswith(b"\t")
                if content_limit:
                    assert len(ln)<=content_limit
            joined=b"".join(raw_lines)
            assert len(joined)==content_chars
            assert not qs["error"]
            assert joined==qs["enc"]
            assert all(c<128 for c in joined)
            assert not any(ln.endswith(b"\t") for ln in raw_lines)
            assert joined==qs["enc"]
            # strict parse of consecutive escapes
            txt=joined.decode("ascii"); dec_list=[]; i=0
            while i<len(txt):
                if fmt in ("primary","check","line76","line72","nowrap","escape-boundary","longlabel","lf","no-header-footer"):
                    assert txt[i]=="\\",txt[i:i+10]
                    od=txt[i+1:i+4]
                    assert len(od)==3 and all(c in "01234567" for c in od)
                    val=int(od,8); assert 0<=val<=255
                    dec_list.append(val); i+=4
                elif fmt in ("minimal","two"):
                    # iterative backtracking parse to exactly
                    # len(raw_for_enc) escapes in encoder form
                    # (labelled); no recursion-limit dependence
                    parsed=None; seen=set()
                    stack=[(0,len(raw_for_enc),())]
                    while stack:
                        pos,left,acc=stack.pop()
                        if left==0:
                            if pos==len(txt): parsed=acc; break
                            continue
                        if (pos,left) in seen: continue
                        seen.add((pos,left))
                        if pos>=len(txt) or txt[pos]!="\\": continue
                        opts=[]
                        for ln in (1,2,3):
                            od=txt[pos+1:pos+1+ln]
                            if len(od)!=ln or not all(c in "01234567" for c in od):
                                continue
                            val=int(od,8)
                            if val>255: continue
                            enc="\\"+(format(val,"o") if fmt=="minimal" else ("%02o"%val if val<64 else "%03o"%val))
                            if enc!=txt[pos:pos+1+ln]: continue
                            opts.append((pos+1+ln,left-1,acc+(val,)))
                        for opt in reversed(opts): stack.append(opt)
                    assert parsed is not None
                    dec_list.extend(parsed); i=len(txt)
                elif fmt=="shell":
                    assert txt[i:i+4]=="$'\\u" and txt[i+8]=="'",txt[i:i+10]
                    hx=txt[i+4:i+8]
                    assert len(hx)==4 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=9
                elif fmt=="bare":
                    assert txt[i:i+2]=="\\u"; hx=txt[i+2:i+6]
                    assert len(hx)==4 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=6
                elif fmt=="octalansi":
                    assert txt[i:i+3]=="$'\\" and txt[i+6]=="'"; od=txt[i+3:i+6]
                    assert len(od)==3 and all(c in "01234567" for c in od)
                    dec_list.append(int(od,8)); i+=7
                elif fmt=="hexansi":
                    assert txt[i:i+4]=="$'\\x" and txt[i+6]=="'"; hx=txt[i+4:i+6]
                    assert len(hx)==2 and hx==hx.upper()
                    dec_list.append(int(hx,16)); i+=7
                elif fmt=="regex":
                    assert txt[i:i+3]=="\\x{" and txt[i+6]=="}"
                    hx=txt[i+3:i+6]; assert len(hx)==3 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=7
                elif fmt=="js":
                    assert txt[i:i+3]=="\\u{" and txt[i+6]=="}"
                    hx=txt[i+3:i+6]
                    assert len(hx)==3 and hx==hx.upper() and hx[0]!="0"
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=7
                elif fmt=="uesc":
                    assert txt[i:i+2]=="\\u"; hx=txt[i+2:i+6]
                    assert len(hx)==4 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=6
                elif fmt=="xesc":
                    assert txt[i:i+2]=="\\x"; hx=txt[i+2:i+4]
                    assert len(hx)==2 and hx==hx.upper()
                    dec_list.append(int(hx,16)); i+=4
                elif fmt=="octal":
                    assert txt[i]=="\\"; od=txt[i+1:i+4]
                    assert len(od)==3 and all(c in "01234567" for c in od)
                    dec_list.append(int(od,8)); i+=4
                elif fmt=="hent":
                    assert txt[i:i+3]=="&#x" and txt[i+6]==";"
                    hx=txt[i+3:i+6]; assert len(hx)==3 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=7
                elif fmt=="css":
                    assert txt[i]=="\\"; hx=txt[i+1:i+7]
                    assert len(hx)==6 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=7
                elif fmt=="leadzero":
                    assert txt[i:i+4]=="\\x{0" and txt[i+7]=="}"
                    hx=txt[i+4:i+7]; assert len(hx)==3 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=8
                elif fmt=="direct" and txt[i]!="\\":
                    assert 32<=ord(txt[i])<=126
                    dec_list.append(ord(txt[i])); i+=1
                elif fmt=="direct":
                    od=txt[i+1:i+4]
                    assert len(od)==3 and all(c in "01234567" for c in od)
                    val=int(od,8); assert 0<=val<=255
                    dec_list.append(val); i+=4
                else:
                    raise AssertionError(fmt)
            dec_enc=bytes(dec_list)
            assert dec_enc==raw_for_enc
            re_body,re_qs=_uesc_body(dec_enc)
            assert re_body==body
            assert re_qs["literal_chars"]==literal_chars
            assert re_qs["escaped_triplets"]==escaped_triplets
            assert (re_qs["litws"],re_qs["escws"])==(litws,escws)
            assert re_qs["soft_breaks"]==soft_breaks
            assert re_qs["line_lengths"]==line_lengths
            assert re_qs["delim_positions"]==qs["delim_positions"]
            assert re_qs["term_positions"]==qs["term_positions"]
            if fmt=="check":
                assert len(dec_enc)>=4
                dec_data=dec_enc[:-4]
                assert dec_enc[-4:]==hashlib.sha256(
                    hashlib.sha256(dec_data).digest()).digest()[:4]
            else:
                dec_data=dec_enc
            assert dec_data==raw_data
            assert len(dec_data)==data_bytes
        except Exception:
            dec_ok=False
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec_ok and dec==tokens and
                        len(packed)==(N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[0,1,N,N,N,0,0,total_bytes-data_bytes,
                        data_bytes,0,N,0,0,N,0]]
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=0,
                    short_total=byte_pad_bits,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=1,block_size=4096,
                    block_sizes=[N],block_starts=[0],
                    block_headers=[total_bytes-data_bytes],
                    n_chunks=n_lines,chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([byte_pad_bits],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([total_bytes-data_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=total_bytes-data_bytes,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,padding=byte_pad_bits,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=0,end_bytes=0,record_pad=0,
                    total_bytes=total_bytes,chksum=escaped_triplets)
    def _hex_encode(tokens,fmt="primary",
                   container_excluded=False,
                   header_footer_excluded=False,
                   padding_excluded=False,
                   crlfs_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
            raw_data=bytes(index[t]&255 for t in tokens)
        elif data_mode=="utf8":
            raw_data=b"".join(t.encode()+b"\n" for t in tokens)
            data_bytes=len(raw_data); data_bits=8*data_bytes
            dict_bytes=0
        elif data_mode=="dict":
            dict_raw=b"".join(a.encode()+b"\n" for a in alpha)
            dict_bytes=len(dict_raw)
            raw_data=dict_raw+bytes(packed)
            data_bytes=len(raw_data); data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0; raw_data=bytes(packed)
        byte_pad_bits=data_bytes*8-data_bits
        content_limit=64; label="IDENTIFIERS"
        if fmt=="line76": content_limit=76
        elif fmt=="line72": content_limit=72
        elif fmt=="nowrap": content_limit=0
        elif fmt=="escape-boundary": content_limit=64
        elif fmt=="longlabel": label="IDENTIFIERS DATA"
        eol=b"\n" if fmt=="lf" else b"\r\n"
        header_line=("-----BEGIN %s-----"%label).encode()+eol
        footer_line=("-----END %s-----"%label).encode()+eol
        header_eol=len(eol); footer_eol=len(eol)
        raw_for_enc=raw_data
        checksum_bytes=0
        if fmt=="check":
            raw_for_enc=raw_data+hashlib.sha256(
                hashlib.sha256(raw_data).digest()).digest()[:4]
            checksum_bytes=4
        # Pinned PEM-style hex escape rendering:
        # each data byte b -> exactly 4 ASCII chars
        # backslash, lowercase x, 2 uppercase hex
        # digits (C-style hex escape, labelled), no
        # separators, body wrapped exactly 64
        # chars/line except last (may split escape),
        # CRLF lines, final CRLF.
        offset=0
        def _uesc_body(data):
            # byte b -> backslash,x,2 uppercase hex.
            toks=[]; literal=0; escapes=0; backslash=0
            marker=0; hexvals=[]; lead0=0
            for byte in data:
                if fmt=="minimal":
                    tok="\\x"+format(byte,"X")
                elif fmt=="two":
                    tok="\\u%04X"%byte
                elif fmt=="shell":
                    tok="$'\\u%04X'"%(256+byte)
                elif fmt=="lowercase":
                    tok="\\x%02x"%byte
                elif fmt=="bare":
                    tok="\\u%04X"%(256+byte)
                elif fmt=="octalansi":
                    tok="$'\\%03o'"%byte
                elif fmt=="hexansi":
                    tok="$'\\x%02X'"%byte
                elif fmt=="regex":
                    tok="\\x{%03X}"%(256+byte)
                elif fmt=="js":
                    tok="\\u{%03X}"%(256+byte)
                elif fmt=="uesc":
                    tok="\\u%04X"%(256+byte)
                elif fmt=="css":
                    tok="\\%06X"%(256+byte)
                elif fmt=="hent":
                    tok="&#x%03X;"%(256+byte)
                elif fmt=="xesc":
                    tok="\\x%02X"%byte
                elif fmt=="octal":
                    tok="\\%03o"%byte
                elif fmt=="direct":
                    if 32<=byte<=126 and byte!=92:
                        tok=chr(byte); literal+=1; toks.append(tok); continue
                    tok="\\x%02X"%byte
                else:
                    tok="\\x%02X"%byte
                escapes+=1; toks.append(tok)
                if tok.startswith("&#x"):
                    hx=tok[3:-1]
                elif tok.startswith("$'\\u"):
                    hx=tok[4:-1]
                elif tok.startswith("$'\\x"):
                    hx=tok[4:-1]
                elif tok.startswith("$'\\"):
                    hx=tok[3:-1]
                elif tok.startswith("\\u{") or tok.startswith("\\x{"):
                    hx=tok[3:-1]
                elif tok.startswith("\\u") or tok.startswith("\\x"):
                    hx=tok[2:]
                elif tok.startswith("\\"):
                    hx=tok[1:]
                else:
                    hx=""
                if hx:
                    if fmt in ("octal","octalansi"):
                        hexvals.extend(int(c,8) for c in hx)
                    else:
                        hexvals.extend(int(c,16) for c in hx)
                    if hx[0]=="0": lead0+=1
            enc="".join(toks).encode("ascii")
            if fmt=="escape-boundary":
                contents=[]; cur=b""
                for tok in toks:
                    tb=tok.encode("ascii")
                    if cur and len(cur)+len(tb)>64:
                        contents.append(cur); cur=b""
                    cur+=tb
                if cur: contents.append(cur)
            elif content_limit:
                contents=[enc[i:i+content_limit]
                          for i in range(0,len(enc),content_limit)]
            else:
                contents=[enc] if enc else []
            body=b"".join(c+eol for c in contents)
            backslash=enc.count(b"\\"); marker=lead0
            hexdist=[hexvals.count(v) for v in range(8 if fmt in ("octal","octalansi") else 16)]
            stats=dict(
                literal_chars=literal,
                escaped_triplets=escapes,
                litws=backslash,
                escws=marker,
                content_chars=sum(len(c) for c in contents),
                n_lines=len(contents),
                soft_breaks=max(0,len(contents)-1),
                line_lengths=[len(c) for c in contents],
                contents=contents,
                delim_positions=hexdist,
                term_positions=[len(hexvals)],
                error="",enc=enc)
            return body,stats
        body,qs=_uesc_body(raw_for_enc)
        literal_chars=qs["literal_chars"]
        escaped_triplets=qs["escaped_triplets"]
        litws=qs["litws"]; escws=qs["escws"]
        content_chars=qs["content_chars"]
        n_lines=qs["n_lines"]; soft_breaks=qs["soft_breaks"]
        line_lengths=qs["line_lengths"]
        max_line=max(line_lengths) if line_lengths else 0
        mean_line=(r(sum(line_lengths)/len(line_lengths))
                   if line_lengths else 0.0)
        body_ending_bytes=(n_lines*len(eol)
                           if n_lines else 0)
        encoded_total=content_chars
        groups=len(raw_for_enc)
        padding_chars=escaped_triplets
        if fmt=="no-header-footer":
            text=body
        else:
            text=header_line+body+footer_line
        total_bytes=len(text)
        if header_footer_excluded:
            total_bytes-=(len(header_line)+len(footer_line))
        if crlfs_excluded:
            total_bytes-=(body_ending_bytes+
                          header_eol+footer_eol)
        B=8*total_bytes
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        payload=data_bits; header=B-payload
        control_total=B-8*data_bytes
        if container_excluded: control_total=0
        split=[len(header_line)-header_eol,header_eol,
               literal_chars,escaped_triplets,content_chars,
               content_limit,body_ending_bytes,
               len(footer_line)-footer_eol,footer_eol,
               len(text),n_lines,data_bytes,data_bits,
               byte_pad_bits,soft_breaks,groups]
        header_fields=[content_limit,label,len(header_line),
                       len(footer_line),content_chars,
                       escaped_triplets,n_lines,data_bytes,
                       len(text),literal_chars,litws,escws,
                       soft_breaks,max_line,mean_line,
                       (len(eol) if n_lines else 0),
                       checksum_bytes,line_lengths,
                       qs["delim_positions"],offset,
                       [qs["term_positions"],qs["error"]]]
        container_bytes=[split,header_fields,data_bytes,
                         total_bytes,n_lines,content_chars,
                         escaped_triplets,byte_pad_bits,data_bits,
                         1,[len(header_line),len(body),
                            len(footer_line)],
                         [content_limit,label,data_bytes],label,
                         litws,dict_bytes,1,0,[data_bytes],0,0,
                         "hex-escape"]
        dec_ok=True
        try:
            btext=text
            if fmt!="no-header-footer":
                assert btext.startswith(header_line)
                btext=btext[len(header_line):]
                assert btext.endswith(footer_line)
                btext=btext[:-len(footer_line)]
            assert btext==body
            if btext:
                assert btext.endswith(eol)
                raw_lines=btext[:-len(eol)].split(eol)
            else:
                raw_lines=[]
            assert len(raw_lines)==n_lines
            for i,ln in enumerate(raw_lines):
                if fmt!="direct":
                    assert not ln.endswith(b" ")
                assert not ln.endswith(b"\t")
                if content_limit:
                    assert len(ln)<=content_limit
            joined=b"".join(raw_lines)
            assert len(joined)==content_chars
            assert not qs["error"]
            assert joined==qs["enc"]
            assert all(c<128 for c in joined)
            assert not any(ln.endswith(b"\t") for ln in raw_lines)
            assert joined==qs["enc"]
            # strict parse of consecutive escapes
            txt=joined.decode("ascii"); dec_list=[]; i=0
            while i<len(txt):
                if fmt in ("primary","check","line76","line72","nowrap","escape-boundary","longlabel","lf","no-header-footer"):
                    assert txt[i:i+2]=="\\x",txt[i:i+10]
                    hx=txt[i+2:i+4]
                    assert len(hx)==2 and all(c in "0123456789ABCDEF" for c in hx)
                    val=int(hx,16); assert 0<=val<=255
                    dec_list.append(val); i+=4
                elif fmt=="lowercase":
                    assert txt[i:i+2]=="\\x",txt[i:i+10]
                    hx=txt[i+2:i+4]
                    assert len(hx)==2 and all(c in "0123456789abcdef" for c in hx)
                    dec_list.append(int(hx,16)); i+=4
                elif fmt=="two":
                    assert txt[i:i+2]=="\\u",txt[i:i+10]
                    hx=txt[i+2:i+6]
                    assert len(hx)==4 and all(c in "0123456789ABCDEF" for c in hx)
                    cp=int(hx,16); assert 0<=cp<=255
                    dec_list.append(cp); i+=6
                elif fmt=="minimal":
                    # iterative backtracking parse to exactly
                    # len(raw_for_enc) escapes in encoder form
                    # (labelled); no recursion-limit dependence
                    parsed=None; seen=set()
                    stack=[(0,len(raw_for_enc),())]
                    while stack:
                        pos,left,acc=stack.pop()
                        if left==0:
                            if pos==len(txt): parsed=acc; break
                            continue
                        if (pos,left) in seen: continue
                        seen.add((pos,left))
                        if txt[pos:pos+2]!="\\x": continue
                        opts=[]
                        for ln in (1,2):
                            hx=txt[pos+2:pos+2+ln]
                            if len(hx)!=ln or not all(c in "0123456789ABCDEF" for c in hx):
                                continue
                            val=int(hx,16)
                            if "\\x"+format(val,"X")!=txt[pos:pos+2+ln]: continue
                            opts.append((pos+2+ln,left-1,acc+(val,)))
                        for opt in reversed(opts): stack.append(opt)
                    assert parsed is not None
                    dec_list.extend(parsed); i=len(txt)
                elif fmt=="shell":
                    assert txt[i:i+4]=="$'\\u" and txt[i+8]=="'",txt[i:i+10]
                    hx=txt[i+4:i+8]
                    assert len(hx)==4 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=9
                elif fmt=="bare":
                    assert txt[i:i+2]=="\\u"; hx=txt[i+2:i+6]
                    assert len(hx)==4 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=6
                elif fmt=="octalansi":
                    assert txt[i:i+3]=="$'\\" and txt[i+6]=="'"; od=txt[i+3:i+6]
                    assert len(od)==3 and all(c in "01234567" for c in od)
                    dec_list.append(int(od,8)); i+=7
                elif fmt=="hexansi":
                    assert txt[i:i+4]=="$'\\x" and txt[i+6]=="'"; hx=txt[i+4:i+6]
                    assert len(hx)==2 and hx==hx.upper()
                    dec_list.append(int(hx,16)); i+=7
                elif fmt=="regex":
                    assert txt[i:i+3]=="\\x{" and txt[i+6]=="}"
                    hx=txt[i+3:i+6]; assert len(hx)==3 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=7
                elif fmt=="js":
                    assert txt[i:i+3]=="\\u{" and txt[i+6]=="}"
                    hx=txt[i+3:i+6]
                    assert len(hx)==3 and hx==hx.upper() and hx[0]!="0"
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=7
                elif fmt=="uesc":
                    assert txt[i:i+2]=="\\u"; hx=txt[i+2:i+6]
                    assert len(hx)==4 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=6
                elif fmt=="xesc":
                    assert txt[i:i+2]=="\\x"; hx=txt[i+2:i+4]
                    assert len(hx)==2 and hx==hx.upper()
                    dec_list.append(int(hx,16)); i+=4
                elif fmt=="octal":
                    assert txt[i]=="\\"; od=txt[i+1:i+4]
                    assert len(od)==3 and all(c in "01234567" for c in od)
                    dec_list.append(int(od,8)); i+=4
                elif fmt=="hent":
                    assert txt[i:i+3]=="&#x" and txt[i+6]==";"
                    hx=txt[i+3:i+6]; assert len(hx)==3 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=7
                elif fmt=="css":
                    assert txt[i]=="\\"; hx=txt[i+1:i+7]
                    assert len(hx)==6 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=7
                elif fmt=="leadzero":
                    assert txt[i:i+4]=="\\x{0" and txt[i+7]=="}"
                    hx=txt[i+4:i+7]; assert len(hx)==3 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=8
                elif fmt=="direct" and txt[i]!="\\":
                    assert 32<=ord(txt[i])<=126
                    dec_list.append(ord(txt[i])); i+=1
                elif fmt=="direct":
                    assert txt[i:i+2]=="\\x"
                    hx=txt[i+2:i+4]
                    assert len(hx)==2 and all(c in "0123456789ABCDEF" for c in hx)
                    dec_list.append(int(hx,16)); i+=4
                else:
                    raise AssertionError(fmt)
            dec_enc=bytes(dec_list)
            assert dec_enc==raw_for_enc
            re_body,re_qs=_uesc_body(dec_enc)
            assert re_body==body
            assert re_qs["literal_chars"]==literal_chars
            assert re_qs["escaped_triplets"]==escaped_triplets
            assert (re_qs["litws"],re_qs["escws"])==(litws,escws)
            assert re_qs["soft_breaks"]==soft_breaks
            assert re_qs["line_lengths"]==line_lengths
            assert re_qs["delim_positions"]==qs["delim_positions"]
            assert re_qs["term_positions"]==qs["term_positions"]
            if fmt=="check":
                assert len(dec_enc)>=4
                dec_data=dec_enc[:-4]
                assert dec_enc[-4:]==hashlib.sha256(
                    hashlib.sha256(dec_data).digest()).digest()[:4]
            else:
                dec_data=dec_enc
            assert dec_data==raw_data
            assert len(dec_data)==data_bytes
        except Exception:
            dec_ok=False
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec_ok and dec==tokens and
                        len(packed)==(N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[0,1,N,N,N,0,0,total_bytes-data_bytes,
                        data_bytes,0,N,0,0,N,0]]
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=0,
                    short_total=byte_pad_bits,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=1,block_size=4096,
                    block_sizes=[N],block_starts=[0],
                    block_headers=[total_bytes-data_bytes],
                    n_chunks=n_lines,chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([byte_pad_bits],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([total_bytes-data_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=total_bytes-data_bytes,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,padding=byte_pad_bits,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=0,end_bytes=0,record_pad=0,
                    total_bytes=total_bytes,chksum=escaped_triplets)
    def _binary_encode(tokens,fmt="primary",
                   container_excluded=False,
                   header_footer_excluded=False,
                   padding_excluded=False,
                   crlfs_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
            raw_data=bytes(index[t]&255 for t in tokens)
        elif data_mode=="utf8":
            raw_data=b"".join(t.encode()+b"\n" for t in tokens)
            data_bytes=len(raw_data); data_bits=8*data_bytes
            dict_bytes=0
        elif data_mode=="dict":
            dict_raw=b"".join(a.encode()+b"\n" for a in alpha)
            dict_bytes=len(dict_raw)
            raw_data=dict_raw+bytes(packed)
            data_bytes=len(raw_data); data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0; raw_data=bytes(packed)
        byte_pad_bits=data_bytes*8-data_bits
        content_limit=64; label="IDENTIFIERS"
        if fmt=="line76": content_limit=76
        elif fmt=="line72": content_limit=72
        elif fmt=="nowrap": content_limit=0
        elif fmt=="escape-boundary": content_limit=60
        elif fmt=="longlabel": label="IDENTIFIERS DATA"
        eol=b"\n" if fmt=="lf" else b"\r\n"
        header_line=("-----BEGIN %s-----"%label).encode()+eol
        footer_line=("-----END %s-----"%label).encode()+eol
        header_eol=len(eol); footer_eol=len(eol)
        raw_for_enc=raw_data
        checksum_bytes=0
        if fmt=="check":
            raw_for_enc=raw_data+hashlib.sha256(
                hashlib.sha256(raw_data).digest()).digest()[:4]
            checksum_bytes=4
        # Pinned PEM-style binary escape rendering:
        # each data byte b -> exactly 10 ASCII chars
        # backslash, lowercase b, 8 binary digits
        # zero-padded MSB-first (labelled), no
        # separators, body wrapped exactly 64
        # chars/line except last (may split escape),
        # CRLF lines, final CRLF.
        offset=0
        def _uesc_body(data):
            # byte b -> backslash,b,8 binary digits.
            toks=[]; literal=0; escapes=0; backslash=0
            marker=0; hexvals=[]; lead0=0
            for byte in data:
                if fmt=="minimal":
                    tok="\\b"+format(byte,"b")
                elif fmt=="two":
                    bits8=format(byte,"08b")
                    tok="\\b"+bits8[:4]+"_"+bits8[4:]
                elif fmt=="shell":
                    tok="$'\\u%04X'"%(256+byte)
                elif fmt=="lowercase":
                    tok="0b"+format(byte,"08b")
                elif fmt=="bare":
                    tok="\\u%04X"%(256+byte)
                elif fmt=="octalansi":
                    tok="$'\\%03o'"%byte
                elif fmt=="hexansi":
                    tok="$'\\x%02X'"%byte
                elif fmt=="regex":
                    tok="\\x{%03X}"%(256+byte)
                elif fmt=="js":
                    tok="\\u{%03X}"%(256+byte)
                elif fmt=="uesc":
                    tok="\\u%04X"%(256+byte)
                elif fmt=="css":
                    tok="\\%06X"%(256+byte)
                elif fmt=="hent":
                    tok="&#x%03X;"%(256+byte)
                elif fmt=="xesc":
                    tok="\\x%02X"%byte
                elif fmt=="octal":
                    tok="\\%03o"%byte
                elif fmt=="direct":
                    if 32<=byte<=126 and byte!=92:
                        tok=chr(byte); literal+=1; toks.append(tok); continue
                    tok="\\b"+format(byte,"08b")
                else:
                    tok="\\b"+format(byte,"08b")
                escapes+=1; toks.append(tok)
                if tok.startswith("&#x"):
                    hx=tok[3:-1]
                elif tok.startswith("$'\\u"):
                    hx=tok[4:-1]
                elif tok.startswith("$'\\x"):
                    hx=tok[4:-1]
                elif tok.startswith("$'\\"):
                    hx=tok[3:-1]
                elif tok.startswith("\\u{") or tok.startswith("\\x{"):
                    hx=tok[3:-1]
                elif tok.startswith("\\b") or tok.startswith("0b"):
                    hx=tok[2:].replace("_","")
                elif tok.startswith("\\u") or tok.startswith("\\x"):
                    hx=tok[2:]
                elif tok.startswith("\\"):
                    hx=tok[1:]
                else:
                    hx=""
                if hx:
                    if fmt in ("octal","octalansi"):
                        hexvals.extend(int(c,8) for c in hx)
                    elif fmt in ("primary","check","line76","line72","nowrap","escape-boundary","longlabel","lf","no-header-footer","minimal","two","lowercase","direct"):
                        hexvals.extend(int(c,2) for c in hx if c in "01")
                    else:
                        hexvals.extend(int(c,16) for c in hx)
                    if hx[0]=="0": lead0+=1
            enc="".join(toks).encode("ascii")
            if fmt=="escape-boundary":
                contents=[]; cur=b""
                for tok in toks:
                    tb=tok.encode("ascii")
                    if cur and len(cur)+len(tb)>60:
                        contents.append(cur); cur=b""
                    cur+=tb
                if cur: contents.append(cur)
            elif content_limit:
                contents=[enc[i:i+content_limit]
                          for i in range(0,len(enc),content_limit)]
            else:
                contents=[enc] if enc else []
            body=b"".join(c+eol for c in contents)
            backslash=enc.count(b"\\"); marker=(hexvals.count(1) if fmt in ("primary","check","line76","line72","nowrap","escape-boundary","longlabel","lf","no-header-footer","minimal","two","lowercase","direct") else lead0)
            hexdist=[hexvals.count(v) for v in range(2 if fmt in ("primary","check","line76","line72","nowrap","escape-boundary","longlabel","lf","no-header-footer","minimal","two","lowercase","direct") else (8 if fmt in ("octal","octalansi") else 16))]
            stats=dict(
                literal_chars=literal,
                escaped_triplets=escapes,
                litws=backslash,
                escws=marker,
                content_chars=sum(len(c) for c in contents),
                n_lines=len(contents),
                soft_breaks=max(0,len(contents)-1),
                line_lengths=[len(c) for c in contents],
                contents=contents,
                delim_positions=hexdist,
                term_positions=[len(hexvals)],
                error="",enc=enc)
            return body,stats
        body,qs=_uesc_body(raw_for_enc)
        literal_chars=qs["literal_chars"]
        escaped_triplets=qs["escaped_triplets"]
        litws=qs["litws"]; escws=qs["escws"]
        content_chars=qs["content_chars"]
        n_lines=qs["n_lines"]; soft_breaks=qs["soft_breaks"]
        line_lengths=qs["line_lengths"]
        max_line=max(line_lengths) if line_lengths else 0
        mean_line=(r(sum(line_lengths)/len(line_lengths))
                   if line_lengths else 0.0)
        body_ending_bytes=(n_lines*len(eol)
                           if n_lines else 0)
        encoded_total=content_chars
        groups=len(raw_for_enc)
        padding_chars=escaped_triplets
        if fmt=="no-header-footer":
            text=body
        else:
            text=header_line+body+footer_line
        total_bytes=len(text)
        if header_footer_excluded:
            total_bytes-=(len(header_line)+len(footer_line))
        if crlfs_excluded:
            total_bytes-=(body_ending_bytes+
                          header_eol+footer_eol)
        B=8*total_bytes
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        payload=data_bits; header=B-payload
        control_total=B-8*data_bytes
        if container_excluded: control_total=0
        split=[len(header_line)-header_eol,header_eol,
               literal_chars,escaped_triplets,content_chars,
               content_limit,body_ending_bytes,
               len(footer_line)-footer_eol,footer_eol,
               len(text),n_lines,data_bytes,data_bits,
               byte_pad_bits,soft_breaks,groups]
        header_fields=[content_limit,label,len(header_line),
                       len(footer_line),content_chars,
                       escaped_triplets,n_lines,data_bytes,
                       len(text),literal_chars,litws,escws,
                       soft_breaks,max_line,mean_line,
                       (len(eol) if n_lines else 0),
                       checksum_bytes,line_lengths,
                       qs["delim_positions"],offset,
                       [qs["term_positions"],qs["error"]]]
        container_bytes=[split,header_fields,data_bytes,
                         total_bytes,n_lines,content_chars,
                         escaped_triplets,byte_pad_bits,data_bits,
                         1,[len(header_line),len(body),
                            len(footer_line)],
                         [content_limit,label,data_bytes],label,
                         litws,dict_bytes,1,0,[data_bytes],0,0,
                         "binary-escape"]
        dec_ok=True
        try:
            btext=text
            if fmt!="no-header-footer":
                assert btext.startswith(header_line)
                btext=btext[len(header_line):]
                assert btext.endswith(footer_line)
                btext=btext[:-len(footer_line)]
            assert btext==body
            if btext:
                assert btext.endswith(eol)
                raw_lines=btext[:-len(eol)].split(eol)
            else:
                raw_lines=[]
            assert len(raw_lines)==n_lines
            for i,ln in enumerate(raw_lines):
                if fmt!="direct":
                    assert not ln.endswith(b" ")
                assert not ln.endswith(b"\t")
                if content_limit:
                    assert len(ln)<=content_limit
            joined=b"".join(raw_lines)
            assert len(joined)==content_chars
            assert not qs["error"]
            assert joined==qs["enc"]
            assert all(c<128 for c in joined)
            assert not any(ln.endswith(b"\t") for ln in raw_lines)
            assert joined==qs["enc"]
            # strict parse of consecutive escapes
            txt=joined.decode("ascii"); dec_list=[]; i=0
            while i<len(txt):
                if fmt in ("primary","check","line76","line72","nowrap","escape-boundary","longlabel","lf","no-header-footer"):
                    assert txt[i:i+2]=="\\b",txt[i:i+10]
                    hx=txt[i+2:i+10]
                    assert len(hx)==8 and all(c in "01" for c in hx)
                    val=int(hx,2); assert 0<=val<=255
                    dec_list.append(val); i+=10
                elif fmt=="lowercase":
                    assert txt[i:i+2]=="0b",txt[i:i+10]
                    hx=txt[i+2:i+10]
                    assert len(hx)==8 and all(c in "01" for c in hx)
                    dec_list.append(int(hx,2)); i+=10
                elif fmt=="two":
                    assert txt[i:i+2]=="\\b" and txt[i+6]=="_",txt[i:i+11]
                    hx=txt[i+2:i+6]+txt[i+7:i+11]
                    assert len(hx)==8 and all(c in "01" for c in hx)
                    dec_list.append(int(hx,2)); i+=11
                elif fmt=="minimal":
                    # iterative backtracking parse to exactly
                    # len(raw_for_enc) escapes in encoder form
                    # (labelled); no recursion-limit dependence
                    parsed=None; seen=set()
                    stack=[(0,len(raw_for_enc),())]
                    while stack:
                        pos,left,acc=stack.pop()
                        if left==0:
                            if pos==len(txt): parsed=acc; break
                            continue
                        if (pos,left) in seen: continue
                        seen.add((pos,left))
                        if txt[pos:pos+2]!="\\b": continue
                        opts=[]
                        for ln in range(1,9):
                            hx=txt[pos+2:pos+2+ln]
                            if len(hx)!=ln or not all(c in "01" for c in hx):
                                continue
                            val=int(hx,2)
                            if "\\b"+format(val,"b")!=txt[pos:pos+2+ln]: continue
                            opts.append((pos+2+ln,left-1,acc+(val,)))
                        for opt in reversed(opts): stack.append(opt)
                    assert parsed is not None
                    dec_list.extend(parsed); i=len(txt)
                elif fmt=="shell":
                    assert txt[i:i+4]=="$'\\u" and txt[i+8]=="'",txt[i:i+10]
                    hx=txt[i+4:i+8]
                    assert len(hx)==4 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=9
                elif fmt=="bare":
                    assert txt[i:i+2]=="\\u"; hx=txt[i+2:i+6]
                    assert len(hx)==4 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=6
                elif fmt=="octalansi":
                    assert txt[i:i+3]=="$'\\" and txt[i+6]=="'"; od=txt[i+3:i+6]
                    assert len(od)==3 and all(c in "01234567" for c in od)
                    dec_list.append(int(od,8)); i+=7
                elif fmt=="hexansi":
                    assert txt[i:i+4]=="$'\\x" and txt[i+6]=="'"; hx=txt[i+4:i+6]
                    assert len(hx)==2 and hx==hx.upper()
                    dec_list.append(int(hx,16)); i+=7
                elif fmt=="regex":
                    assert txt[i:i+3]=="\\x{" and txt[i+6]=="}"
                    hx=txt[i+3:i+6]; assert len(hx)==3 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=7
                elif fmt=="js":
                    assert txt[i:i+3]=="\\u{" and txt[i+6]=="}"
                    hx=txt[i+3:i+6]
                    assert len(hx)==3 and hx==hx.upper() and hx[0]!="0"
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=7
                elif fmt=="uesc":
                    assert txt[i:i+2]=="\\u"; hx=txt[i+2:i+6]
                    assert len(hx)==4 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=6
                elif fmt=="xesc":
                    assert txt[i:i+2]=="\\x"; hx=txt[i+2:i+4]
                    assert len(hx)==2 and hx==hx.upper()
                    dec_list.append(int(hx,16)); i+=4
                elif fmt=="octal":
                    assert txt[i]=="\\"; od=txt[i+1:i+4]
                    assert len(od)==3 and all(c in "01234567" for c in od)
                    dec_list.append(int(od,8)); i+=4
                elif fmt=="hent":
                    assert txt[i:i+3]=="&#x" and txt[i+6]==";"
                    hx=txt[i+3:i+6]; assert len(hx)==3 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=7
                elif fmt=="css":
                    assert txt[i]=="\\"; hx=txt[i+1:i+7]
                    assert len(hx)==6 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=7
                elif fmt=="leadzero":
                    assert txt[i:i+4]=="\\x{0" and txt[i+7]=="}"
                    hx=txt[i+4:i+7]; assert len(hx)==3 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=8
                elif fmt=="direct" and txt[i]!="\\":
                    assert 32<=ord(txt[i])<=126
                    dec_list.append(ord(txt[i])); i+=1
                elif fmt=="direct":
                    assert txt[i:i+2]=="\\b"
                    hx=txt[i+2:i+10]
                    assert len(hx)==8 and all(c in "01" for c in hx)
                    dec_list.append(int(hx,2)); i+=10
                else:
                    raise AssertionError(fmt)
            dec_enc=bytes(dec_list)
            assert dec_enc==raw_for_enc
            re_body,re_qs=_uesc_body(dec_enc)
            assert re_body==body
            assert re_qs["literal_chars"]==literal_chars
            assert re_qs["escaped_triplets"]==escaped_triplets
            assert (re_qs["litws"],re_qs["escws"])==(litws,escws)
            assert re_qs["soft_breaks"]==soft_breaks
            assert re_qs["line_lengths"]==line_lengths
            assert re_qs["delim_positions"]==qs["delim_positions"]
            assert re_qs["term_positions"]==qs["term_positions"]
            if fmt=="check":
                assert len(dec_enc)>=4
                dec_data=dec_enc[:-4]
                assert dec_enc[-4:]==hashlib.sha256(
                    hashlib.sha256(dec_data).digest()).digest()[:4]
            else:
                dec_data=dec_enc
            assert dec_data==raw_data
            assert len(dec_data)==data_bytes
        except Exception:
            dec_ok=False
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec_ok and dec==tokens and
                        len(packed)==(N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[0,1,N,N,N,0,0,total_bytes-data_bytes,
                        data_bytes,0,N,0,0,N,0]]
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=0,
                    short_total=byte_pad_bits,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=1,block_size=4096,
                    block_sizes=[N],block_starts=[0],
                    block_headers=[total_bytes-data_bytes],
                    n_chunks=n_lines,chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([byte_pad_bits],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([total_bytes-data_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=total_bytes-data_bytes,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,padding=byte_pad_bits,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=0,end_bytes=0,record_pad=0,
                    total_bytes=total_bytes,chksum=escaped_triplets)
    def _decimal_encode(tokens,fmt="primary",
                   container_excluded=False,
                   header_footer_excluded=False,
                   padding_excluded=False,
                   crlfs_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
            raw_data=bytes(index[t]&255 for t in tokens)
        elif data_mode=="utf8":
            raw_data=b"".join(t.encode()+b"\n" for t in tokens)
            data_bytes=len(raw_data); data_bits=8*data_bytes
            dict_bytes=0
        elif data_mode=="dict":
            dict_raw=b"".join(a.encode()+b"\n" for a in alpha)
            dict_bytes=len(dict_raw)
            raw_data=dict_raw+bytes(packed)
            data_bytes=len(raw_data); data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0; raw_data=bytes(packed)
        byte_pad_bits=data_bytes*8-data_bits
        content_limit=64; label="IDENTIFIERS"
        if fmt=="line76": content_limit=76
        elif fmt=="line72": content_limit=72
        elif fmt=="nowrap": content_limit=0
        elif fmt=="escape-boundary": content_limit=60
        elif fmt=="longlabel": label="IDENTIFIERS DATA"
        eol=b"\n" if fmt=="lf" else b"\r\n"
        header_line=("-----BEGIN %s-----"%label).encode()+eol
        footer_line=("-----END %s-----"%label).encode()+eol
        header_eol=len(eol); footer_eol=len(eol)
        raw_for_enc=raw_data
        checksum_bytes=0
        if fmt=="check":
            raw_for_enc=raw_data+hashlib.sha256(
                hashlib.sha256(raw_data).digest()).digest()[:4]
            checksum_bytes=4
        # Pinned PEM-style decimal escape rendering:
        # each data byte b -> exactly 5 ASCII chars
        # backslash, lowercase d, 3 decimal digits
        # zero-padded 000-255 (labelled), no
        # separators, body wrapped exactly 64
        # chars/line except last (may split escape),
        # CRLF lines, final CRLF.
        offset=0
        def _uesc_body(data):
            # byte b -> backslash,d,3 decimal digits.
            toks=[]; literal=0; escapes=0; backslash=0
            marker=0; hexvals=[]; lead0=0
            for byte in data:
                if fmt=="minimal":
                    tok="\\d"+str(byte)
                elif fmt=="two":
                    tok="&#%d;"%(256+byte)
                elif fmt=="shell":
                    tok="$'\\u%04X'"%(256+byte)
                elif fmt=="lowercase":
                    tok="\\b"+format(byte,"08b")
                elif fmt=="bare":
                    tok="\\u%04X"%(256+byte)
                elif fmt=="octalansi":
                    tok="$'\\%03o'"%byte
                elif fmt=="hexansi":
                    tok="$'\\x%02X'"%byte
                elif fmt=="regex":
                    tok="\\x{%03X}"%(256+byte)
                elif fmt=="js":
                    tok="\\u{%03X}"%(256+byte)
                elif fmt=="uesc":
                    tok="\\u%04X"%(256+byte)
                elif fmt=="css":
                    tok="\\%06X"%(256+byte)
                elif fmt=="hent":
                    tok="&#x%03X;"%(256+byte)
                elif fmt=="xesc":
                    tok="\\x%02X"%byte
                elif fmt=="octal":
                    tok="\\%03o"%byte
                elif fmt=="direct":
                    if 32<=byte<=126 and byte!=92:
                        tok=chr(byte); literal+=1; toks.append(tok); continue
                    tok="\\d%03d"%byte
                else:
                    tok="\\d%03d"%byte
                escapes+=1; toks.append(tok)
                if tok.startswith("&#x"):
                    hx=tok[3:-1]
                elif tok.startswith("&#"):
                    hx=tok[2:-1]
                elif tok.startswith("$'\\u"):
                    hx=tok[4:-1]
                elif tok.startswith("$'\\x"):
                    hx=tok[4:-1]
                elif tok.startswith("$'\\"):
                    hx=tok[3:-1]
                elif tok.startswith("\\u{") or tok.startswith("\\x{"):
                    hx=tok[3:-1]
                elif tok.startswith("\\b") or tok.startswith("\\d"):
                    hx=tok[2:]
                elif tok.startswith("\\u") or tok.startswith("\\x"):
                    hx=tok[2:]
                elif tok.startswith("\\"):
                    hx=tok[1:]
                else:
                    hx=""
                if hx:
                    if fmt in ("octal","octalansi"):
                        hexvals.extend(int(c,8) for c in hx)
                    elif fmt=="lowercase":
                        hexvals.extend(int(c,2) for c in hx if c in "01")
                    elif fmt in ("primary","check","line76","line72","nowrap","escape-boundary","longlabel","lf","no-header-footer","minimal","two","direct"):
                        hexvals.extend(int(c,10) for c in hx if c.isdigit())
                    else:
                        hexvals.extend(int(c,16) for c in hx)
                    if hx[0]=="0": lead0+=1
            enc="".join(toks).encode("ascii")
            if fmt=="escape-boundary":
                contents=[]; cur=b""
                for tok in toks:
                    tb=tok.encode("ascii")
                    if cur and len(cur)+len(tb)>60:
                        contents.append(cur); cur=b""
                    cur+=tb
                if cur: contents.append(cur)
            elif content_limit:
                contents=[enc[i:i+content_limit]
                          for i in range(0,len(enc),content_limit)]
            else:
                contents=[enc] if enc else []
            body=b"".join(c+eol for c in contents)
            backslash=enc.count(b"\\"); marker=(hexvals.count(0) if fmt in ("primary","check","line76","line72","nowrap","escape-boundary","longlabel","lf","no-header-footer","minimal","two","direct") else (hexvals.count(1) if fmt=="lowercase" else lead0))
            hexdist=[hexvals.count(v) for v in range(10 if fmt in ("primary","check","line76","line72","nowrap","escape-boundary","longlabel","lf","no-header-footer","minimal","two","direct") else (2 if fmt=="lowercase" else (8 if fmt in ("octal","octalansi") else 16)))]
            stats=dict(
                literal_chars=literal,
                escaped_triplets=escapes,
                litws=backslash,
                escws=marker,
                content_chars=sum(len(c) for c in contents),
                n_lines=len(contents),
                soft_breaks=max(0,len(contents)-1),
                line_lengths=[len(c) for c in contents],
                contents=contents,
                delim_positions=hexdist,
                term_positions=[len(hexvals)],
                error="",enc=enc)
            return body,stats
        body,qs=_uesc_body(raw_for_enc)
        literal_chars=qs["literal_chars"]
        escaped_triplets=qs["escaped_triplets"]
        litws=qs["litws"]; escws=qs["escws"]
        content_chars=qs["content_chars"]
        n_lines=qs["n_lines"]; soft_breaks=qs["soft_breaks"]
        line_lengths=qs["line_lengths"]
        max_line=max(line_lengths) if line_lengths else 0
        mean_line=(r(sum(line_lengths)/len(line_lengths))
                   if line_lengths else 0.0)
        body_ending_bytes=(n_lines*len(eol)
                           if n_lines else 0)
        encoded_total=content_chars
        groups=len(raw_for_enc)
        padding_chars=escaped_triplets
        if fmt=="no-header-footer":
            text=body
        else:
            text=header_line+body+footer_line
        total_bytes=len(text)
        if header_footer_excluded:
            total_bytes-=(len(header_line)+len(footer_line))
        if crlfs_excluded:
            total_bytes-=(body_ending_bytes+
                          header_eol+footer_eol)
        B=8*total_bytes
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        payload=data_bits; header=B-payload
        control_total=B-8*data_bytes
        if container_excluded: control_total=0
        split=[len(header_line)-header_eol,header_eol,
               literal_chars,escaped_triplets,content_chars,
               content_limit,body_ending_bytes,
               len(footer_line)-footer_eol,footer_eol,
               len(text),n_lines,data_bytes,data_bits,
               byte_pad_bits,soft_breaks,groups]
        header_fields=[content_limit,label,len(header_line),
                       len(footer_line),content_chars,
                       escaped_triplets,n_lines,data_bytes,
                       len(text),literal_chars,litws,escws,
                       soft_breaks,max_line,mean_line,
                       (len(eol) if n_lines else 0),
                       checksum_bytes,line_lengths,
                       qs["delim_positions"],offset,
                       [qs["term_positions"],qs["error"]]]
        container_bytes=[split,header_fields,data_bytes,
                         total_bytes,n_lines,content_chars,
                         escaped_triplets,byte_pad_bits,data_bits,
                         1,[len(header_line),len(body),
                            len(footer_line)],
                         [content_limit,label,data_bytes],label,
                         litws,dict_bytes,1,0,[data_bytes],0,0,
                         "decimal-escape"]
        dec_ok=True
        try:
            btext=text
            if fmt!="no-header-footer":
                assert btext.startswith(header_line)
                btext=btext[len(header_line):]
                assert btext.endswith(footer_line)
                btext=btext[:-len(footer_line)]
            assert btext==body
            if btext:
                assert btext.endswith(eol)
                raw_lines=btext[:-len(eol)].split(eol)
            else:
                raw_lines=[]
            assert len(raw_lines)==n_lines
            for i,ln in enumerate(raw_lines):
                if fmt!="direct":
                    assert not ln.endswith(b" ")
                assert not ln.endswith(b"\t")
                if content_limit:
                    assert len(ln)<=content_limit
            joined=b"".join(raw_lines)
            assert len(joined)==content_chars
            assert not qs["error"]
            assert joined==qs["enc"]
            assert all(c<128 for c in joined)
            assert not any(ln.endswith(b"\t") for ln in raw_lines)
            assert joined==qs["enc"]
            # strict parse of consecutive escapes
            txt=joined.decode("ascii"); dec_list=[]; i=0
            while i<len(txt):
                if fmt in ("primary","check","line76","line72","nowrap","escape-boundary","longlabel","lf","no-header-footer"):
                    assert txt[i:i+2]=="\\d",txt[i:i+10]
                    hx=txt[i+2:i+5]
                    assert len(hx)==3 and all(c.isdigit() for c in hx)
                    val=int(hx,10); assert 0<=val<=255
                    dec_list.append(val); i+=5
                elif fmt=="lowercase":
                    assert txt[i:i+2]=="\\b",txt[i:i+10]
                    hx=txt[i+2:i+10]
                    assert len(hx)==8 and all(c in "01" for c in hx)
                    dec_list.append(int(hx,2)); i+=10
                elif fmt=="two":
                    assert txt[i:i+2]=="&#" and txt[i+5]==";",txt[i:i+10]
                    hx=txt[i+2:i+5]
                    assert len(hx)==3 and all(c.isdigit() for c in hx)
                    cp=int(hx,10); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=6
                elif fmt=="minimal":
                    parsed=None; seen=set()
                    stack=[(0,len(raw_for_enc),())]
                    while stack:
                        pos,left,acc=stack.pop()
                        if left==0:
                            if pos==len(txt): parsed=acc; break
                            continue
                        if (pos,left) in seen: continue
                        seen.add((pos,left))
                        if txt[pos:pos+2]!="\\d": continue
                        opts=[]
                        for ln in range(1,4):
                            hx=txt[pos+2:pos+2+ln]
                            if len(hx)!=ln or not all(c.isdigit() for c in hx):
                                continue
                            val=int(hx,10)
                            if val>255: continue
                            if "\\d"+str(val)!=txt[pos:pos+2+ln]: continue
                            opts.append((pos+2+ln,left-1,acc+(val,)))
                        for opt in reversed(opts): stack.append(opt)
                    assert parsed is not None
                    dec_list.extend(parsed); i=len(txt)
                elif fmt=="shell":
                    assert txt[i:i+4]=="$'\\u" and txt[i+8]=="'",txt[i:i+10]
                    hx=txt[i+4:i+8]
                    assert len(hx)==4 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=9
                elif fmt=="bare":
                    assert txt[i:i+2]=="\\u"; hx=txt[i+2:i+6]
                    assert len(hx)==4 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=6
                elif fmt=="octalansi":
                    assert txt[i:i+3]=="$'\\" and txt[i+6]=="'"; od=txt[i+3:i+6]
                    assert len(od)==3 and all(c in "01234567" for c in od)
                    dec_list.append(int(od,8)); i+=7
                elif fmt=="hexansi":
                    assert txt[i:i+4]=="$'\\x" and txt[i+6]=="'"; hx=txt[i+4:i+6]
                    assert len(hx)==2 and hx==hx.upper()
                    dec_list.append(int(hx,16)); i+=7
                elif fmt=="regex":
                    assert txt[i:i+3]=="\\x{" and txt[i+6]=="}"
                    hx=txt[i+3:i+6]; assert len(hx)==3 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=7
                elif fmt=="js":
                    assert txt[i:i+3]=="\\u{" and txt[i+6]=="}"
                    hx=txt[i+3:i+6]
                    assert len(hx)==3 and hx==hx.upper() and hx[0]!="0"
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=7
                elif fmt=="uesc":
                    assert txt[i:i+2]=="\\u"; hx=txt[i+2:i+6]
                    assert len(hx)==4 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=6
                elif fmt=="xesc":
                    assert txt[i:i+2]=="\\x"; hx=txt[i+2:i+4]
                    assert len(hx)==2 and hx==hx.upper()
                    dec_list.append(int(hx,16)); i+=4
                elif fmt=="octal":
                    assert txt[i]=="\\"; od=txt[i+1:i+4]
                    assert len(od)==3 and all(c in "01234567" for c in od)
                    dec_list.append(int(od,8)); i+=4
                elif fmt=="hent":
                    assert txt[i:i+3]=="&#x" and txt[i+6]==";"
                    hx=txt[i+3:i+6]; assert len(hx)==3 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=7
                elif fmt=="css":
                    assert txt[i]=="\\"; hx=txt[i+1:i+7]
                    assert len(hx)==6 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=7
                elif fmt=="leadzero":
                    assert txt[i:i+4]=="\\x{0" and txt[i+7]=="}"
                    hx=txt[i+4:i+7]; assert len(hx)==3 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=8
                elif fmt=="direct" and txt[i]!="\\":
                    assert 32<=ord(txt[i])<=126
                    dec_list.append(ord(txt[i])); i+=1
                elif fmt=="direct":
                    assert txt[i:i+2]=="\\d"
                    hx=txt[i+2:i+5]
                    assert len(hx)==3 and all(c.isdigit() for c in hx)
                    val=int(hx,10); assert 0<=val<=255
                    dec_list.append(val); i+=5
                else:
                    raise AssertionError(fmt)
            dec_enc=bytes(dec_list)
            assert dec_enc==raw_for_enc
            re_body,re_qs=_uesc_body(dec_enc)
            assert re_body==body
            assert re_qs["literal_chars"]==literal_chars
            assert re_qs["escaped_triplets"]==escaped_triplets
            assert (re_qs["litws"],re_qs["escws"])==(litws,escws)
            assert re_qs["soft_breaks"]==soft_breaks
            assert re_qs["line_lengths"]==line_lengths
            assert re_qs["delim_positions"]==qs["delim_positions"]
            assert re_qs["term_positions"]==qs["term_positions"]
            if fmt=="check":
                assert len(dec_enc)>=4
                dec_data=dec_enc[:-4]
                assert dec_enc[-4:]==hashlib.sha256(
                    hashlib.sha256(dec_data).digest()).digest()[:4]
            else:
                dec_data=dec_enc
            assert dec_data==raw_data
            assert len(dec_data)==data_bytes
        except Exception:
            dec_ok=False
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec_ok and dec==tokens and
                        len(packed)==(N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[0,1,N,N,N,0,0,total_bytes-data_bytes,
                        data_bytes,0,N,0,0,N,0]]
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=0,
                    short_total=byte_pad_bits,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=1,block_size=4096,
                    block_sizes=[N],block_starts=[0],
                    block_headers=[total_bytes-data_bytes],
                    n_chunks=n_lines,chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([byte_pad_bits],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([total_bytes-data_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=total_bytes-data_bytes,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,padding=byte_pad_bits,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=0,end_bytes=0,record_pad=0,
                    total_bytes=total_bytes,chksum=escaped_triplets)
    def _ternary_encode(tokens,fmt="primary",
                   container_excluded=False,
                   header_footer_excluded=False,
                   padding_excluded=False,
                   crlfs_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
            raw_data=bytes(index[t]&255 for t in tokens)
        elif data_mode=="utf8":
            raw_data=b"".join(t.encode()+b"\n" for t in tokens)
            data_bytes=len(raw_data); data_bits=8*data_bytes
            dict_bytes=0
        elif data_mode=="dict":
            dict_raw=b"".join(a.encode()+b"\n" for a in alpha)
            dict_bytes=len(dict_raw)
            raw_data=dict_raw+bytes(packed)
            data_bytes=len(raw_data); data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0; raw_data=bytes(packed)
        byte_pad_bits=data_bytes*8-data_bits
        content_limit=64; label="IDENTIFIERS"
        if fmt=="line76": content_limit=76
        elif fmt=="line72": content_limit=72
        elif fmt=="nowrap": content_limit=0
        elif fmt=="escape-boundary": content_limit=60
        elif fmt=="longlabel": label="IDENTIFIERS DATA"
        eol=b"\n" if fmt=="lf" else b"\r\n"
        header_line=("-----BEGIN %s-----"%label).encode()+eol
        footer_line=("-----END %s-----"%label).encode()+eol
        header_eol=len(eol); footer_eol=len(eol)
        raw_for_enc=raw_data
        checksum_bytes=0
        if fmt=="check":
            raw_for_enc=raw_data+hashlib.sha256(
                hashlib.sha256(raw_data).digest()).digest()[:4]
            checksum_bytes=4
        # Pinned PEM-style ternary escape rendering:
        # each data byte b -> exactly 8 ASCII chars
        # backslash, lowercase t, 6 ternary digits
        # zero-padded 000000-100110 (labelled), no
        # separators, body wrapped exactly 64
        # chars/line except last (may split escape),
        # CRLF lines, final CRLF.
        offset=0
        def _tern(byte,pad=6):
            ds=[]; v=byte
            for _ in range(6):
                ds.append(str(v%3)); v//=3
            t="".join(reversed(ds))
            return t if pad else (t.lstrip("0") or "0")
        def _uesc_body(data):
            # byte b -> backslash,t,6 ternary digits.
            toks=[]; literal=0; escapes=0; backslash=0
            marker=0; hexvals=[]; lead0=0
            for byte in data:
                if fmt=="minimal":
                    tok="\\t"+_tern(byte,pad=0)
                elif fmt=="two":
                    tok="\\d%03d"%byte
                elif fmt=="decent":
                    tok="&#%d;"%(256+byte)
                elif fmt=="shell":
                    tok="$'\\u%04X'"%(256+byte)
                elif fmt=="lowercase":
                    tok="\\b"+format(byte,"08b")
                elif fmt=="bare":
                    tok="\\u%04X"%(256+byte)
                elif fmt=="octalansi":
                    tok="$'\\%03o'"%byte
                elif fmt=="hexansi":
                    tok="$'\\x%02X'"%byte
                elif fmt=="regex":
                    tok="\\x{%03X}"%(256+byte)
                elif fmt=="js":
                    tok="\\u{%03X}"%(256+byte)
                elif fmt=="uesc":
                    tok="\\u%04X"%(256+byte)
                elif fmt=="css":
                    tok="\\%06X"%(256+byte)
                elif fmt=="hent":
                    tok="&#x%03X;"%(256+byte)
                elif fmt=="xesc":
                    tok="\\x%02X"%byte
                elif fmt=="octal":
                    tok="\\%03o"%byte
                elif fmt=="direct":
                    if 32<=byte<=126 and byte!=92:
                        tok=chr(byte); literal+=1; toks.append(tok); continue
                    tok="\\t"+_tern(byte)
                else:
                    tok="\\t"+_tern(byte)
                escapes+=1; toks.append(tok)
                if tok.startswith("&#x"):
                    hx=tok[3:-1]
                elif tok.startswith("&#"):
                    hx=tok[2:-1]
                elif tok.startswith("$'\\u"):
                    hx=tok[4:-1]
                elif tok.startswith("$'\\x"):
                    hx=tok[4:-1]
                elif tok.startswith("$'\\"):
                    hx=tok[3:-1]
                elif tok.startswith("\\u{") or tok.startswith("\\x{"):
                    hx=tok[3:-1]
                elif tok.startswith("\\b") or tok.startswith("\\d") or tok.startswith("\\t"):
                    hx=tok[2:]
                elif tok.startswith("\\u") or tok.startswith("\\x"):
                    hx=tok[2:]
                elif tok.startswith("\\"):
                    hx=tok[1:]
                else:
                    hx=""
                if hx:
                    if fmt in ("octal","octalansi"):
                        hexvals.extend(int(c,8) for c in hx)
                    elif fmt=="lowercase":
                        hexvals.extend(int(c,2) for c in hx if c in "01")
                    elif fmt in ("primary","check","line76","line72","nowrap","escape-boundary","longlabel","lf","no-header-footer","minimal","direct"):
                        hexvals.extend(int(c,3) for c in hx if c in "012")
                    elif fmt in ("two","decent"):
                        hexvals.extend(int(c,10) for c in hx if c.isdigit())
                    else:
                        hexvals.extend(int(c,16) for c in hx)
                    if hx[0]=="0": lead0+=1
            enc="".join(toks).encode("ascii")
            if fmt=="escape-boundary":
                contents=[]; cur=b""
                for tok in toks:
                    tb=tok.encode("ascii")
                    if cur and len(cur)+len(tb)>60:
                        contents.append(cur); cur=b""
                    cur+=tb
                if cur: contents.append(cur)
            elif content_limit:
                contents=[enc[i:i+content_limit]
                          for i in range(0,len(enc),content_limit)]
            else:
                contents=[enc] if enc else []
            body=b"".join(c+eol for c in contents)
            backslash=enc.count(b"\\"); marker=(hexvals.count(0) if fmt in ("primary","check","line76","line72","nowrap","escape-boundary","longlabel","lf","no-header-footer","minimal","direct") or fmt in ("two","decent") else (hexvals.count(1) if fmt=="lowercase" else lead0))
            hexdist=[hexvals.count(v) for v in range(3 if fmt in ("primary","check","line76","line72","nowrap","escape-boundary","longlabel","lf","no-header-footer","minimal","direct") else (10 if fmt in ("two","decent") else (2 if fmt=="lowercase" else (8 if fmt in ("octal","octalansi") else 16))))]
            stats=dict(
                literal_chars=literal,
                escaped_triplets=escapes,
                litws=backslash,
                escws=marker,
                content_chars=sum(len(c) for c in contents),
                n_lines=len(contents),
                soft_breaks=max(0,len(contents)-1),
                line_lengths=[len(c) for c in contents],
                contents=contents,
                delim_positions=hexdist,
                term_positions=[len(hexvals)],
                error="",enc=enc)
            return body,stats
        body,qs=_uesc_body(raw_for_enc)
        literal_chars=qs["literal_chars"]
        escaped_triplets=qs["escaped_triplets"]
        litws=qs["litws"]; escws=qs["escws"]
        content_chars=qs["content_chars"]
        n_lines=qs["n_lines"]; soft_breaks=qs["soft_breaks"]
        line_lengths=qs["line_lengths"]
        max_line=max(line_lengths) if line_lengths else 0
        mean_line=(r(sum(line_lengths)/len(line_lengths))
                   if line_lengths else 0.0)
        body_ending_bytes=(n_lines*len(eol)
                           if n_lines else 0)
        encoded_total=content_chars
        groups=len(raw_for_enc)
        padding_chars=escaped_triplets
        if fmt=="no-header-footer":
            text=body
        else:
            text=header_line+body+footer_line
        total_bytes=len(text)
        if header_footer_excluded:
            total_bytes-=(len(header_line)+len(footer_line))
        if crlfs_excluded:
            total_bytes-=(body_ending_bytes+
                          header_eol+footer_eol)
        B=8*total_bytes
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        payload=data_bits; header=B-payload
        control_total=B-8*data_bytes
        if container_excluded: control_total=0
        split=[len(header_line)-header_eol,header_eol,
               literal_chars,escaped_triplets,content_chars,
               content_limit,body_ending_bytes,
               len(footer_line)-footer_eol,footer_eol,
               len(text),n_lines,data_bytes,data_bits,
               byte_pad_bits,soft_breaks,groups]
        header_fields=[content_limit,label,len(header_line),
                       len(footer_line),content_chars,
                       escaped_triplets,n_lines,data_bytes,
                       len(text),literal_chars,litws,escws,
                       soft_breaks,max_line,mean_line,
                       (len(eol) if n_lines else 0),
                       checksum_bytes,line_lengths,
                       qs["delim_positions"],offset,
                       [qs["term_positions"],qs["error"]]]
        container_bytes=[split,header_fields,data_bytes,
                         total_bytes,n_lines,content_chars,
                         escaped_triplets,byte_pad_bits,data_bits,
                         1,[len(header_line),len(body),
                            len(footer_line)],
                         [content_limit,label,data_bytes],label,
                         litws,dict_bytes,1,0,[data_bytes],0,0,
                         "ternary-escape"]
        dec_ok=True
        try:
            btext=text
            if fmt!="no-header-footer":
                assert btext.startswith(header_line)
                btext=btext[len(header_line):]
                assert btext.endswith(footer_line)
                btext=btext[:-len(footer_line)]
            assert btext==body
            if btext:
                assert btext.endswith(eol)
                raw_lines=btext[:-len(eol)].split(eol)
            else:
                raw_lines=[]
            assert len(raw_lines)==n_lines
            for i,ln in enumerate(raw_lines):
                if fmt!="direct":
                    assert not ln.endswith(b" ")
                assert not ln.endswith(b"\t")
                if content_limit:
                    assert len(ln)<=content_limit
            joined=b"".join(raw_lines)
            assert len(joined)==content_chars
            assert not qs["error"]
            assert joined==qs["enc"]
            assert all(c<128 for c in joined)
            assert not any(ln.endswith(b"\t") for ln in raw_lines)
            assert joined==qs["enc"]
            # strict parse of consecutive escapes
            txt=joined.decode("ascii"); dec_list=[]; i=0
            while i<len(txt):
                if fmt in ("primary","check","line76","line72","nowrap","escape-boundary","longlabel","lf","no-header-footer"):
                    assert txt[i:i+2]=="\\t",txt[i:i+10]
                    hx=txt[i+2:i+8]
                    assert len(hx)==6 and all(c in "012" for c in hx)
                    val=int(hx,3); assert 0<=val<=255
                    dec_list.append(val); i+=8
                elif fmt=="lowercase":
                    assert txt[i:i+2]=="\\b",txt[i:i+10]
                    hx=txt[i+2:i+10]
                    assert len(hx)==8 and all(c in "01" for c in hx)
                    dec_list.append(int(hx,2)); i+=10
                elif fmt=="two":
                    assert txt[i:i+2]=="\\d",txt[i:i+10]
                    hx=txt[i+2:i+5]
                    assert len(hx)==3 and all(c.isdigit() for c in hx)
                    val=int(hx,10); assert 0<=val<=255
                    dec_list.append(val); i+=5
                elif fmt=="decent":
                    assert txt[i:i+2]=="&#" and txt[i+5]==";",txt[i:i+10]
                    hx=txt[i+2:i+5]
                    assert len(hx)==3 and all(c.isdigit() for c in hx)
                    cp=int(hx,10); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=6
                elif fmt=="minimal":
                    parsed=None; seen=set()
                    stack=[(0,len(raw_for_enc),())]
                    while stack:
                        pos,left,acc=stack.pop()
                        if left==0:
                            if pos==len(txt): parsed=acc; break
                            continue
                        if (pos,left) in seen: continue
                        seen.add((pos,left))
                        if txt[pos:pos+2]!="\\t": continue
                        opts=[]
                        for ln in range(1,7):
                            hx=txt[pos+2:pos+2+ln]
                            if len(hx)!=ln or not all(c in "012" for c in hx):
                                continue
                            val=int(hx,3)
                            if val>255: continue
                            if "\\t"+_tern(val,pad=0)!=txt[pos:pos+2+ln]: continue
                            opts.append((pos+2+ln,left-1,acc+(val,)))
                        for opt in reversed(opts): stack.append(opt)
                    assert parsed is not None
                    dec_list.extend(parsed); i=len(txt)
                elif fmt=="shell":
                    assert txt[i:i+4]=="$'\\u" and txt[i+8]=="'",txt[i:i+10]
                    hx=txt[i+4:i+8]
                    assert len(hx)==4 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=9
                elif fmt=="bare":
                    assert txt[i:i+2]=="\\u"; hx=txt[i+2:i+6]
                    assert len(hx)==4 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=6
                elif fmt=="octalansi":
                    assert txt[i:i+3]=="$'\\" and txt[i+6]=="'"; od=txt[i+3:i+6]
                    assert len(od)==3 and all(c in "01234567" for c in od)
                    dec_list.append(int(od,8)); i+=7
                elif fmt=="hexansi":
                    assert txt[i:i+4]=="$'\\x" and txt[i+6]=="'"; hx=txt[i+4:i+6]
                    assert len(hx)==2 and hx==hx.upper()
                    dec_list.append(int(hx,16)); i+=7
                elif fmt=="regex":
                    assert txt[i:i+3]=="\\x{" and txt[i+6]=="}"
                    hx=txt[i+3:i+6]; assert len(hx)==3 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=7
                elif fmt=="js":
                    assert txt[i:i+3]=="\\u{" and txt[i+6]=="}"
                    hx=txt[i+3:i+6]
                    assert len(hx)==3 and hx==hx.upper() and hx[0]!="0"
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=7
                elif fmt=="uesc":
                    assert txt[i:i+2]=="\\u"; hx=txt[i+2:i+6]
                    assert len(hx)==4 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=6
                elif fmt=="xesc":
                    assert txt[i:i+2]=="\\x"; hx=txt[i+2:i+4]
                    assert len(hx)==2 and hx==hx.upper()
                    dec_list.append(int(hx,16)); i+=4
                elif fmt=="octal":
                    assert txt[i]=="\\"; od=txt[i+1:i+4]
                    assert len(od)==3 and all(c in "01234567" for c in od)
                    dec_list.append(int(od,8)); i+=4
                elif fmt=="hent":
                    assert txt[i:i+3]=="&#x" and txt[i+6]==";"
                    hx=txt[i+3:i+6]; assert len(hx)==3 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=7
                elif fmt=="css":
                    assert txt[i]=="\\"; hx=txt[i+1:i+7]
                    assert len(hx)==6 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=7
                elif fmt=="leadzero":
                    assert txt[i:i+4]=="\\x{0" and txt[i+7]=="}"
                    hx=txt[i+4:i+7]; assert len(hx)==3 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=8
                elif fmt=="direct" and txt[i]!="\\":
                    assert 32<=ord(txt[i])<=126
                    dec_list.append(ord(txt[i])); i+=1
                elif fmt=="direct":
                    assert txt[i:i+2]=="\\t"
                    hx=txt[i+2:i+8]
                    assert len(hx)==6 and all(c in "012" for c in hx)
                    val=int(hx,3); assert 0<=val<=255
                    dec_list.append(val); i+=8
                else:
                    raise AssertionError(fmt)
            dec_enc=bytes(dec_list)
            assert dec_enc==raw_for_enc
            re_body,re_qs=_uesc_body(dec_enc)
            assert re_body==body
            assert re_qs["literal_chars"]==literal_chars
            assert re_qs["escaped_triplets"]==escaped_triplets
            assert (re_qs["litws"],re_qs["escws"])==(litws,escws)
            assert re_qs["soft_breaks"]==soft_breaks
            assert re_qs["line_lengths"]==line_lengths
            assert re_qs["delim_positions"]==qs["delim_positions"]
            assert re_qs["term_positions"]==qs["term_positions"]
            if fmt=="check":
                assert len(dec_enc)>=4
                dec_data=dec_enc[:-4]
                assert dec_enc[-4:]==hashlib.sha256(
                    hashlib.sha256(dec_data).digest()).digest()[:4]
            else:
                dec_data=dec_enc
            assert dec_data==raw_data
            assert len(dec_data)==data_bytes
        except Exception:
            dec_ok=False
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec_ok and dec==tokens and
                        len(packed)==(N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[0,1,N,N,N,0,0,total_bytes-data_bytes,
                        data_bytes,0,N,0,0,N,0]]
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=0,
                    short_total=byte_pad_bits,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=1,block_size=4096,
                    block_sizes=[N],block_starts=[0],
                    block_headers=[total_bytes-data_bytes],
                    n_chunks=n_lines,chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([byte_pad_bits],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([total_bytes-data_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=total_bytes-data_bytes,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,padding=byte_pad_bits,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=0,end_bytes=0,record_pad=0,
                    total_bytes=total_bytes,chksum=escaped_triplets)
    def _quaternary_encode(tokens,fmt="primary",
                   container_excluded=False,
                   header_footer_excluded=False,
                   padding_excluded=False,
                   crlfs_excluded=False,
                   data_mode="packed",no_matches=False,
                   collect=True):
        tokens=list(tokens); N=len(tokens)
        fr=collections.Counter(tokens); V=len(fr)
        Wlit=(max(1,clog2(V)) if V else 0)
        alpha=sorted(fr); index={a:i for i,a in enumerate(alpha)}
        packed=bytearray()
        if Wlit:
            acc=0; nbits=0
            for t in tokens:
                acc=(acc<<Wlit)|index[t]; nbits+=Wlit
                while nbits>=8:
                    nbits-=8
                    packed.append((acc>>nbits)&255)
                    acc&=(1<<nbits)-1 if nbits else 0
            if nbits:
                packed.append((acc<<(8-nbits))&255)
        if data_mode=="8bit":
            data_bits=8*N; data_bytes=N; dict_bytes=0
            raw_data=bytes(index[t]&255 for t in tokens)
        elif data_mode=="utf8":
            raw_data=b"".join(t.encode()+b"\n" for t in tokens)
            data_bytes=len(raw_data); data_bits=8*data_bytes
            dict_bytes=0
        elif data_mode=="dict":
            dict_raw=b"".join(a.encode()+b"\n" for a in alpha)
            dict_bytes=len(dict_raw)
            raw_data=dict_raw+bytes(packed)
            data_bytes=len(raw_data); data_bits=8*data_bytes
        else:
            data_bits=N*Wlit; data_bytes=(data_bits+7)//8
            dict_bytes=0; raw_data=bytes(packed)
        byte_pad_bits=data_bytes*8-data_bits
        content_limit=64; label="IDENTIFIERS"
        if fmt=="line76": content_limit=76
        elif fmt=="line72": content_limit=72
        elif fmt=="nowrap": content_limit=0
        elif fmt=="escape-boundary": content_limit=60
        elif fmt=="longlabel": label="IDENTIFIERS DATA"
        eol=b"\n" if fmt=="lf" else b"\r\n"
        header_line=("-----BEGIN %s-----"%label).encode()+eol
        footer_line=("-----END %s-----"%label).encode()+eol
        header_eol=len(eol); footer_eol=len(eol)
        raw_for_enc=raw_data
        checksum_bytes=0
        if fmt=="check":
            raw_for_enc=raw_data+hashlib.sha256(
                hashlib.sha256(raw_data).digest()).digest()[:4]
            checksum_bytes=4
        # Pinned PEM-style quaternary escape rendering:
        # each data byte b -> exactly 6 ASCII chars
        # backslash, lowercase q, 4 quaternary digits
        # zero-padded 0000-3333 (labelled), no
        # separators, body wrapped exactly 64
        # chars/line except last (may split escape),
        # CRLF lines, final CRLF.
        offset=0
        def _tern(byte,pad=6):
            ds=[]; v=byte
            for _ in range(6):
                ds.append(str(v%3)); v//=3
            t="".join(reversed(ds))
            return t if pad else (t.lstrip("0") or "0")
        def _quat(byte,pad=4):
            ds=[]; v=byte
            for _ in range(4):
                ds.append(str(v%4)); v//=4
            t="".join(reversed(ds))
            return t if pad else (t.lstrip("0") or "0")
        def _uesc_body(data):
            # byte b -> backslash,q,4 quaternary digits.
            toks=[]; literal=0; escapes=0; backslash=0
            marker=0; hexvals=[]; lead0=0
            for byte in data:
                if fmt=="minimal":
                    tok="\\q"+_quat(byte,pad=0)
                elif fmt=="tern":
                    tok="\\t"+_tern(byte)
                elif fmt=="two":
                    tok="\\d%03d"%byte
                elif fmt=="decent":
                    tok="&#%d;"%(256+byte)
                elif fmt=="shell":
                    tok="$'\\u%04X'"%(256+byte)
                elif fmt=="lowercase":
                    tok="\\b"+format(byte,"08b")
                elif fmt=="bare":
                    tok="\\u%04X"%(256+byte)
                elif fmt=="octalansi":
                    tok="$'\\%03o'"%byte
                elif fmt=="hexansi":
                    tok="$'\\x%02X'"%byte
                elif fmt=="regex":
                    tok="\\x{%03X}"%(256+byte)
                elif fmt=="js":
                    tok="\\u{%03X}"%(256+byte)
                elif fmt=="uesc":
                    tok="\\u%04X"%(256+byte)
                elif fmt=="css":
                    tok="\\%06X"%(256+byte)
                elif fmt=="hent":
                    tok="&#x%03X;"%(256+byte)
                elif fmt=="xesc":
                    tok="\\x%02X"%byte
                elif fmt=="octal":
                    tok="\\%03o"%byte
                elif fmt=="direct":
                    if 32<=byte<=126 and byte!=92:
                        tok=chr(byte); literal+=1; toks.append(tok); continue
                    tok="\\q"+_quat(byte)
                else:
                    tok="\\q"+_quat(byte)
                escapes+=1; toks.append(tok)
                if tok.startswith("&#x"):
                    hx=tok[3:-1]
                elif tok.startswith("&#"):
                    hx=tok[2:-1]
                elif tok.startswith("$'\\u"):
                    hx=tok[4:-1]
                elif tok.startswith("$'\\x"):
                    hx=tok[4:-1]
                elif tok.startswith("$'\\"):
                    hx=tok[3:-1]
                elif tok.startswith("\\u{") or tok.startswith("\\x{"):
                    hx=tok[3:-1]
                elif tok.startswith("\\b") or tok.startswith("\\d") or tok.startswith("\\t") or tok.startswith("\\q"):
                    hx=tok[2:]
                elif tok.startswith("\\u") or tok.startswith("\\x"):
                    hx=tok[2:]
                elif tok.startswith("\\"):
                    hx=tok[1:]
                else:
                    hx=""
                if hx:
                    if fmt in ("octal","octalansi"):
                        hexvals.extend(int(c,8) for c in hx)
                    elif fmt=="lowercase":
                        hexvals.extend(int(c,2) for c in hx if c in "01")
                    elif fmt in ("primary","check","line76","line72","nowrap","escape-boundary","longlabel","lf","no-header-footer","minimal","direct"):
                        hexvals.extend(int(c,4) for c in hx if c in "0123")
                    elif fmt=="tern":
                        hexvals.extend(int(c,3) for c in hx if c in "012")
                    elif fmt in ("two","decent"):
                        hexvals.extend(int(c,10) for c in hx if c.isdigit())
                    else:
                        hexvals.extend(int(c,16) for c in hx)
                    if hx[0]=="0": lead0+=1
            enc="".join(toks).encode("ascii")
            if fmt=="escape-boundary":
                contents=[]; cur=b""
                for tok in toks:
                    tb=tok.encode("ascii")
                    if cur and len(cur)+len(tb)>60:
                        contents.append(cur); cur=b""
                    cur+=tb
                if cur: contents.append(cur)
            elif content_limit:
                contents=[enc[i:i+content_limit]
                          for i in range(0,len(enc),content_limit)]
            else:
                contents=[enc] if enc else []
            body=b"".join(c+eol for c in contents)
            backslash=enc.count(b"\\"); marker=(hexvals.count(0) if fmt in ("primary","check","line76","line72","nowrap","escape-boundary","longlabel","lf","no-header-footer","minimal","direct") or fmt=="tern" or fmt in ("two","decent") else (hexvals.count(1) if fmt=="lowercase" else lead0))
            hexdist=[hexvals.count(v) for v in range(4 if fmt in ("primary","check","line76","line72","nowrap","escape-boundary","longlabel","lf","no-header-footer","minimal","direct") else (3 if fmt=="tern" else (10 if fmt in ("two","decent") else (2 if fmt=="lowercase" else (8 if fmt in ("octal","octalansi") else 16)))))]
            stats=dict(
                literal_chars=literal,
                escaped_triplets=escapes,
                litws=backslash,
                escws=marker,
                content_chars=sum(len(c) for c in contents),
                n_lines=len(contents),
                soft_breaks=max(0,len(contents)-1),
                line_lengths=[len(c) for c in contents],
                contents=contents,
                delim_positions=hexdist,
                term_positions=[len(hexvals)],
                error="",enc=enc)
            return body,stats
        body,qs=_uesc_body(raw_for_enc)
        literal_chars=qs["literal_chars"]
        escaped_triplets=qs["escaped_triplets"]
        litws=qs["litws"]; escws=qs["escws"]
        content_chars=qs["content_chars"]
        n_lines=qs["n_lines"]; soft_breaks=qs["soft_breaks"]
        line_lengths=qs["line_lengths"]
        max_line=max(line_lengths) if line_lengths else 0
        mean_line=(r(sum(line_lengths)/len(line_lengths))
                   if line_lengths else 0.0)
        body_ending_bytes=(n_lines*len(eol)
                           if n_lines else 0)
        encoded_total=content_chars
        groups=len(raw_for_enc)
        padding_chars=escaped_triplets
        if fmt=="no-header-footer":
            text=body
        else:
            text=header_line+body+footer_line
        total_bytes=len(text)
        if header_footer_excluded:
            total_bytes-=(len(header_line)+len(footer_line))
        if crlfs_excluded:
            total_bytes-=(body_ending_bytes+
                          header_eol+footer_eol)
        B=8*total_bytes
        if container_excluded:
            B=data_bits; total_bytes=(data_bits+7)//8
        payload=data_bits; header=B-payload
        control_total=B-8*data_bytes
        if container_excluded: control_total=0
        split=[len(header_line)-header_eol,header_eol,
               literal_chars,escaped_triplets,content_chars,
               content_limit,body_ending_bytes,
               len(footer_line)-footer_eol,footer_eol,
               len(text),n_lines,data_bytes,data_bits,
               byte_pad_bits,soft_breaks,groups]
        header_fields=[content_limit,label,len(header_line),
                       len(footer_line),content_chars,
                       escaped_triplets,n_lines,data_bytes,
                       len(text),literal_chars,litws,escws,
                       soft_breaks,max_line,mean_line,
                       (len(eol) if n_lines else 0),
                       checksum_bytes,line_lengths,
                       qs["delim_positions"],offset,
                       [qs["term_positions"],qs["error"]]]
        container_bytes=[split,header_fields,data_bytes,
                         total_bytes,n_lines,content_chars,
                         escaped_triplets,byte_pad_bits,data_bits,
                         1,[len(header_line),len(body),
                            len(footer_line)],
                         [content_limit,label,data_bytes],label,
                         litws,dict_bytes,1,0,[data_bytes],0,0,
                         "quaternary-escape"]
        dec_ok=True
        try:
            btext=text
            if fmt!="no-header-footer":
                assert btext.startswith(header_line)
                btext=btext[len(header_line):]
                assert btext.endswith(footer_line)
                btext=btext[:-len(footer_line)]
            assert btext==body
            if btext:
                assert btext.endswith(eol)
                raw_lines=btext[:-len(eol)].split(eol)
            else:
                raw_lines=[]
            assert len(raw_lines)==n_lines
            for i,ln in enumerate(raw_lines):
                if fmt!="direct":
                    assert not ln.endswith(b" ")
                assert not ln.endswith(b"\t")
                if content_limit:
                    assert len(ln)<=content_limit
            joined=b"".join(raw_lines)
            assert len(joined)==content_chars
            assert not qs["error"]
            assert joined==qs["enc"]
            assert all(c<128 for c in joined)
            assert not any(ln.endswith(b"\t") for ln in raw_lines)
            assert joined==qs["enc"]
            # strict parse of consecutive escapes
            txt=joined.decode("ascii"); dec_list=[]; i=0
            while i<len(txt):
                if fmt in ("primary","check","line76","line72","nowrap","escape-boundary","longlabel","lf","no-header-footer"):
                    assert txt[i:i+2]=="\\q",txt[i:i+10]
                    hx=txt[i+2:i+6]
                    assert len(hx)==4 and all(c in "0123" for c in hx)
                    val=int(hx,4); assert 0<=val<=255
                    dec_list.append(val); i+=6
                elif fmt=="tern":
                    assert txt[i:i+2]=="\\t",txt[i:i+10]
                    hx=txt[i+2:i+8]
                    assert len(hx)==6 and all(c in "012" for c in hx)
                    val=int(hx,3); assert 0<=val<=255
                    dec_list.append(val); i+=8
                elif fmt=="lowercase":
                    assert txt[i:i+2]=="\\b",txt[i:i+10]
                    hx=txt[i+2:i+10]
                    assert len(hx)==8 and all(c in "01" for c in hx)
                    dec_list.append(int(hx,2)); i+=10
                elif fmt=="two":
                    assert txt[i:i+2]=="\\d",txt[i:i+10]
                    hx=txt[i+2:i+5]
                    assert len(hx)==3 and all(c.isdigit() for c in hx)
                    val=int(hx,10); assert 0<=val<=255
                    dec_list.append(val); i+=5
                elif fmt=="decent":
                    assert txt[i:i+2]=="&#" and txt[i+5]==";",txt[i:i+10]
                    hx=txt[i+2:i+5]
                    assert len(hx)==3 and all(c.isdigit() for c in hx)
                    cp=int(hx,10); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=6
                elif fmt=="minimal":
                    # Iterative DP parse (no recursion, no
                    # exponential backtracking): layer k =
                    # positions reachable after k escapes.
                    layers=[{0}]; parents=[]
                    for _k in range(len(raw_for_enc)):
                        nxt={}; 
                        for pos in layers[-1]:
                            if txt[pos:pos+2]!="\\q": continue
                            for ln in range(1,5):
                                hx=txt[pos+2:pos+2+ln]
                                if len(hx)!=ln or not all(c in "0123" for c in hx):
                                    continue
                                val=int(hx,4)
                                if val>255: continue
                                if "\\q"+_quat(val,pad=0)!=txt[pos:pos+2+ln]: continue
                                nxt.setdefault(pos+2+ln,(pos,val))
                        assert nxt
                        parents.append(nxt); layers.append(set(nxt))
                    assert len(txt) in layers[-1]
                    vals=[]; pos=len(txt)
                    for k in range(len(raw_for_enc)-1,-1,-1):
                        prev,val=parents[k][pos]; vals.append(val); pos=prev
                    dec_list.extend(reversed(vals)); i=len(txt)
                elif fmt=="shell":
                    assert txt[i:i+4]=="$'\\u" and txt[i+8]=="'",txt[i:i+10]
                    hx=txt[i+4:i+8]
                    assert len(hx)==4 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=9
                elif fmt=="bare":
                    assert txt[i:i+2]=="\\u"; hx=txt[i+2:i+6]
                    assert len(hx)==4 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=6
                elif fmt=="octalansi":
                    assert txt[i:i+3]=="$'\\" and txt[i+6]=="'"; od=txt[i+3:i+6]
                    assert len(od)==3 and all(c in "01234567" for c in od)
                    dec_list.append(int(od,8)); i+=7
                elif fmt=="hexansi":
                    assert txt[i:i+4]=="$'\\x" and txt[i+6]=="'"; hx=txt[i+4:i+6]
                    assert len(hx)==2 and hx==hx.upper()
                    dec_list.append(int(hx,16)); i+=7
                elif fmt=="regex":
                    assert txt[i:i+3]=="\\x{" and txt[i+6]=="}"
                    hx=txt[i+3:i+6]; assert len(hx)==3 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=7
                elif fmt=="js":
                    assert txt[i:i+3]=="\\u{" and txt[i+6]=="}"
                    hx=txt[i+3:i+6]
                    assert len(hx)==3 and hx==hx.upper() and hx[0]!="0"
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=7
                elif fmt=="uesc":
                    assert txt[i:i+2]=="\\u"; hx=txt[i+2:i+6]
                    assert len(hx)==4 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=6
                elif fmt=="xesc":
                    assert txt[i:i+2]=="\\x"; hx=txt[i+2:i+4]
                    assert len(hx)==2 and hx==hx.upper()
                    dec_list.append(int(hx,16)); i+=4
                elif fmt=="octal":
                    assert txt[i]=="\\"; od=txt[i+1:i+4]
                    assert len(od)==3 and all(c in "01234567" for c in od)
                    dec_list.append(int(od,8)); i+=4
                elif fmt=="hent":
                    assert txt[i:i+3]=="&#x" and txt[i+6]==";"
                    hx=txt[i+3:i+6]; assert len(hx)==3 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=7
                elif fmt=="css":
                    assert txt[i]=="\\"; hx=txt[i+1:i+7]
                    assert len(hx)==6 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=7
                elif fmt=="leadzero":
                    assert txt[i:i+4]=="\\x{0" and txt[i+7]=="}"
                    hx=txt[i+4:i+7]; assert len(hx)==3 and hx==hx.upper()
                    cp=int(hx,16); assert 256<=cp<=511
                    dec_list.append(cp-256); i+=8
                elif fmt=="direct" and txt[i]!="\\":
                    assert 32<=ord(txt[i])<=126
                    dec_list.append(ord(txt[i])); i+=1
                elif fmt=="direct":
                    assert txt[i:i+2]=="\\q"
                    hx=txt[i+2:i+6]
                    assert len(hx)==4 and all(c in "0123" for c in hx)
                    val=int(hx,4); assert 0<=val<=255
                    dec_list.append(val); i+=6
                else:
                    raise AssertionError(fmt)
            dec_enc=bytes(dec_list)
            assert dec_enc==raw_for_enc
            re_body,re_qs=_uesc_body(dec_enc)
            assert re_body==body
            assert re_qs["literal_chars"]==literal_chars
            assert re_qs["escaped_triplets"]==escaped_triplets
            assert (re_qs["litws"],re_qs["escws"])==(litws,escws)
            assert re_qs["soft_breaks"]==soft_breaks
            assert re_qs["line_lengths"]==line_lengths
            assert re_qs["delim_positions"]==qs["delim_positions"]
            assert re_qs["term_positions"]==qs["term_positions"]
            if fmt=="check":
                assert len(dec_enc)>=4
                dec_data=dec_enc[:-4]
                assert dec_enc[-4:]==hashlib.sha256(
                    hashlib.sha256(dec_data).digest()).digest()[:4]
            else:
                dec_data=dec_enc
            assert dec_data==raw_data
            assert len(dec_data)==data_bytes
        except Exception:
            dec_ok=False
        elems=[]; elems_out=[]; attr={}
        lit_counts=collections.Counter(); lit_lens={}
        tok_contains={}; match_cov={}
        overhead_per=(header/N if N else 0.0)
        covered=N
        if collect:
            dec=[]; acc=0; nbits=0; pos=0
            for _ in range(N):
                while nbits<Wlit and pos<len(packed):
                    acc=(acc<<8)|packed[pos]; pos+=1; nbits+=8
                nbits-=Wlit
                dec.append(alpha[(acc>>nbits)&((1<<Wlit)-1)]
                           if Wlit else alpha[0])
                acc&=(1<<nbits)-1 if nbits else 0
            dec_ok=bool(dec_ok and dec==tokens and
                        len(packed)==(N*Wlit+7)//8)
            for i,t in enumerate(tokens):
                elems.append(dict(kind="literal",start=i,chunk=0,
                                  pos=i,lb=-1,span=1,match=None,
                                  slot=-1,lh=-1,ls=-1,extra=0,
                                  repeat=False,sym_kind="symbol",
                                  literals=[(i,t)],charge=Wlit,
                                  mask_share=0.0,
                                  header_share=overhead_per,
                                  tag=0.0,lit_charge=Wlit))
                elems_out.append([i+1,t,index[t],(i+1)*Wlit])
                attr[t]=attr.get(t,0.0)+Wlit+overhead_per
                lit_counts[t]+=1; lit_lens[t]=Wlit
                tok_contains[t]=tok_contains.get(t,0)+1
        chunk_profile=[[0,1,N,N,N,0,0,total_bytes-data_bytes,
                        data_bytes,0,N,0,0,N,0]]
        def _dist(vals,denom):
            cnt=collections.Counter(vals)
            return [[k,cnt[k],r(div(cnt[k],denom))]
                    for k in sorted(cnt)]
        return dict(N=N,V=V,B=B,bpt=div(B,N),header=header,
                    payload=payload,Wlit=Wlit,
                    control_total=control_total,
                    lit_payload_total=0,
                    short_total=byte_pad_bits,
                    long_total=container_bytes,
                    extra_total=payload,
                    lit_main_total=data_bits,
                    match_main_total=0,
                    n_short=0,n_long=0,
                    n_blocks=1,block_size=4096,
                    block_sizes=[N],block_starts=[0],
                    block_headers=[total_bytes-data_bytes],
                    n_chunks=n_lines,chunk_profile=chunk_profile,
                    lb_dist=[],lh_dist=[],ls_dist=[],
                    extra_dist=_dist([byte_pad_bits],1),
                    main_len_dist=_dist([Wlit]*N,N),
                    len_len_dist=_dist([total_bytes-data_bytes],1),
                    distinct_main=0,distinct_len=0,
                    header_per_chunk=total_bytes-data_bytes,
                    elems=elems_out,raw_elems=elems,parse=[],
                    dec_ok=dec_ok,covered=covered,consumed=B,
                    attr=attr,tok_contains=tok_contains,
                    match_cov=match_cov,lit_counts=lit_counts,
                    n_elem=N,n_lit_elem=N,
                    n_lit=N,n_match=0,
                    alpha=alpha,lit_lens=lit_lens,
                    mlens=[],odists=[],rep_slots=[],
                    cov_lit=N,n_unc_chunks=0,n_lzma_chunks=0,
                    eob_bits=0,padding=byte_pad_bits,
                    container_bytes=container_bytes,
                    metadata_bytes=total_bytes,
                    packed_bits=B,overhead=header,
                    data_bytes=data_bytes,
                    data_block_bytes=data_bytes,
                    byte_pad_bits=byte_pad_bits,
                    block_pad_bytes=0,end_bytes=0,record_pad=0,
                    total_bytes=total_bytes,chksum=escaped_triplets)
    def snappy_total_fast(tokens):
        return _snappy_encode(tokens,collect=False)["B"]
    def lzo_total_fast(tokens):
        return _lzo_encode(tokens,collect=False)["B"]
    def lzma_total_fast(tokens):
        return _lzma_encode(tokens,collect=False)["B"]
    def lzf_total_fast(tokens):
        return _lzf_encode(tokens,collect=False)["B"]
    def lzjb_total_fast(tokens):
        return _lzjb_encode(tokens,collect=False)["B"]
    def lzrw_total_fast(tokens):
        return _lzrw_encode(tokens,collect=False)["B"]
    def lznt1_total_fast(tokens):
        return _lznt1_encode(tokens,collect=False)["B"]
    def lzx_total_fast(tokens):
        return _lzx_encode(tokens,collect=False)["B"]
    def bzip2_total_fast(tokens):
        return _bzip2_encode(tokens,collect=False)["B"]
    def xz_total_fast(tokens):
        return _xz_encode(tokens,collect=False)["B"]
    def gzip_total_fast(tokens):
        return _zip_encode(tokens,collect=False,
                           container_override=144)["B"]
    def zlib_total_fast(tokens):
        return _zip_encode(tokens,collect=False,
                           container_override=48)["B"]
    def zip_total_fast(tokens):
        return _zip_encode(tokens,collect=False)["B"]
    def sevenz_total_fast(tokens):
        return _7z_encode(tokens,collect=False)["B"]
    def tar_total_fast(tokens):
        return _tar_encode(tokens,collect=False)["B"]
    def cpio_total_fast(tokens):
        return _cpio_encode(tokens,collect=False)["B"]
    def ar_total_fast(tokens):
        return _ar_encode(tokens,collect=False)["B"]
    def rar_total_fast(tokens):
        return _rar_encode(tokens,collect=False)["B"]
    def cab_total_fast(tokens):
        return _cab_encode(tokens,collect=False)["B"]
    def arj_total_fast(tokens):
        return _arj_encode(tokens,collect=False)["B"]
    def lha_total_fast(tokens):
        return _lha_encode(tokens,collect=False)["B"]
    def arc_total_fast(tokens):
        return _arc_encode(tokens,collect=False)["B"]
    def zoo_total_fast(tokens):
        return _zoo_encode(tokens,collect=False)["B"]
    def pak_total_fast(tokens):
        return _pak_encode(tokens,collect=False)["B"]
    def wad_total_fast(tokens):
        return _wad_encode(tokens,collect=False)["B"]
    def grp_total_fast(tokens):
        return _grp_encode(tokens,collect=False)["B"]
    def hog_total_fast(tokens):
        return _hog_encode(tokens,collect=False)["B"]
    def hqx_total_fast(tokens):
        return _hqx_encode(tokens,collect=False)["B"]
    def uue_total_fast(tokens):
        return _uue_encode(tokens,collect=False)["B"]
    def xxe_total_fast(tokens):
        return _xxe_encode(tokens,collect=False)["B"]
    def yenc_total_fast(tokens):
        return _yenc_encode(tokens,collect=False)["B"]
    def base64_total_fast(tokens):
        return _base64_encode(tokens,collect=False)["B"]
    def base32_total_fast(tokens):
        return _base32_encode(tokens,collect=False)["B"]
    def base16_total_fast(tokens):
        return _base16_encode(tokens,collect=False)["B"]
    def base85_total_fast(tokens):
        return _base85_encode(tokens,collect=False)["B"]
    def base58_total_fast(tokens):
        return _base58_encode(tokens,collect=False)["B"]
    def base62_total_fast(tokens):
        return _base62_encode(tokens,collect=False)["B"]
    def base45_total_fast(tokens):
        return _base45_encode(tokens,collect=False)["B"]
    def z85_total_fast(tokens):
        return _z85_encode(tokens,collect=False)["B"]
    def base91_total_fast(tokens):
        return _base91_encode(tokens,collect=False)["B"]
    def qp_total_fast(tokens):
        return _qp_encode(tokens,collect=False)["B"]
    def pct_total_fast(tokens):
        return _pct_encode(tokens,collect=False)["B"]
    def puny_total_fast(tokens):
        return _puny_encode(tokens,collect=False)["B"]
    def utf7_total_fast(tokens):
        return _utf7_encode(tokens,collect=False)["B"]
    def uesc_total_fast(tokens):
        return _uesc_encode(tokens,collect=False)["B"]
    def hent_total_fast(tokens):
        return _hent_encode(tokens,collect=False)["B"]
    def css_total_fast(tokens):
        return _css_encode(tokens,collect=False)["B"]
    def js_total_fast(tokens):
        return _js_encode(tokens,collect=False)["B"]
    def regex_total_fast(tokens):
        return _regex_encode(tokens,collect=False)["B"]
    def shell_total_fast(tokens):
        return _shell_encode(tokens,collect=False)["B"]
    def octal_total_fast(tokens):
        return _octal_encode(tokens,collect=False)["B"]
    def hex_total_fast(tokens):
        return _hex_encode(tokens,collect=False)["B"]
    def binary_total_fast(tokens):
        return _binary_encode(tokens,collect=False)["B"]
    def decimal_total_fast(tokens):
        return _decimal_encode(tokens,collect=False)["B"]
    def ternary_total_fast(tokens):
        return _ternary_encode(tokens,collect=False)["B"]
    def quaternary_total_fast(tokens):
        return _quaternary_encode(tokens,collect=False)["B"]
    def css_total_fast(tokens):
        return _css_encode(tokens,collect=False)["B"]
    def lz4_total_fast(tokens):
        return _lz4_encode(tokens,collect=False)["B"]
    prim_lz4=_lz4_encode(seq,collect=False)
    B_lz4tot=prim_lz4["B"]; bpt_lz4=prim_lz4["bpt"]
    prim_z=_zstd_encode(seq,collect=False)
    B_z=prim_z["B"]; bpt_z=prim_z["bpt"]
    prim_snappy=_snappy_encode(seq,collect=False)
    B_snappy_tot=prim_snappy["B"]; bpt_snappy_tot=prim_snappy["bpt"]
    prim_lzo=_lzo_encode(seq,collect=False)
    B_lzo_tot=prim_lzo["B"]; bpt_lzo_tot=prim_lzo["bpt"]
    prim_lzma=_lzma_encode(seq,collect=False)
    B_lzma_tot=prim_lzma["B"]; bpt_lzma_tot=prim_lzma["bpt"]
    prim_lzf=_lzf_encode(seq,collect=False)
    B_lzf_tot=prim_lzf["B"]; bpt_lzf_tot=prim_lzf["bpt"]
    prim_lzjb=_lzjb_encode(seq,collect=False)
    B_lzjb_tot=prim_lzjb["B"]; bpt_lzjb_tot=prim_lzjb["bpt"]
    prim_lzrw=_lzrw_encode(seq,collect=False)
    B_lzrw_tot=prim_lzrw["B"]; bpt_lzrw_tot=prim_lzrw["bpt"]
    prim_lznt1=_lznt1_encode(seq,collect=False)
    B_lznt1_tot=prim_lznt1["B"]; bpt_lznt1_tot=prim_lznt1["bpt"]
    prim_lzx_tot=_lzx_encode(seq,collect=False)
    B_lzx_tot=prim_lzx_tot["B"]; bpt_lzx_tot=prim_lzx_tot["bpt"]
    prim_bzip2_tot=_bzip2_encode(seq,collect=False)
    B_bzip2_tot=prim_bzip2_tot["B"]; bpt_bzip2_tot=prim_bzip2_tot["bpt"]
    prim_xz_tot=_xz_encode(seq,collect=False)
    B_xz_tot=prim_xz_tot["B"]; bpt_xz_tot=prim_xz_tot["bpt"]
    prim_gzip_tot=_zip_encode(seq,collect=False,
                              container_override=144)
    B_gzip_tot=prim_gzip_tot["B"]; bpt_gzip=prim_gzip_tot["bpt"]
    prim_zlib_tot=_zip_encode(seq,collect=False,
                              container_override=48)
    B_zlib_tot=prim_zlib_tot["B"]; bpt_zlib=prim_zlib_tot["bpt"]
    prim_zip_tot=_zip_encode(seq,collect=False)
    B_zip_tot=prim_zip_tot["B"]; bpt_zip=prim_zip_tot["bpt"]
    prim_7z_tot=_7z_encode(seq,collect=False)
    B_7z_tot=prim_7z_tot["B"]; bpt_7z=prim_7z_tot["bpt"]
    prim_tar_tot=_tar_encode(seq,collect=False)
    B_tar_tot=prim_tar_tot["B"]; bpt_tar=prim_tar_tot["bpt"]
    prim_cpio_tot=_cpio_encode(seq,collect=False)
    B_cpio_tot=prim_cpio_tot["B"]; bpt_cpio=prim_cpio_tot["bpt"]
    prim_ar_tot=_ar_encode(seq,collect=False)
    B_ar_tot=prim_ar_tot["B"]; bpt_ar=prim_ar_tot["bpt"]
    prim_rar_tot=_rar_encode(seq,collect=False)
    B_rar_tot=prim_rar_tot["B"]; bpt_rar_tot=prim_rar_tot["bpt"]
    prim_cab_tot=_cab_encode(seq,collect=False)
    B_cab_tot=prim_cab_tot["B"]; bpt_cab_tot=prim_cab_tot["bpt"]
    prim_arj_tot=_arj_encode(seq,collect=False)
    B_arj_tot=prim_arj_tot["B"]; bpt_arj_tot=prim_arj_tot["bpt"]
    prim_lha_tot=_lha_encode(seq,collect=False)
    B_lha_tot=prim_lha_tot["B"]; bpt_lha_tot=prim_lha_tot["bpt"]
    prim_arc_tot=_arc_encode(seq,collect=False)
    B_arc_tot=prim_arc_tot["B"]; bpt_arc_tot=prim_arc_tot["bpt"]
    prim_arc_tot=_zoo_encode(seq,collect=False)
    B_zoo_tot=prim_arc_tot["B"]; bpt_zoo_tot=prim_arc_tot["bpt"]
    prim_pak_tot=_pak_encode(seq,collect=False)
    B_pak_tot=prim_pak_tot["B"]; bpt_pak_tot=prim_pak_tot["bpt"]
    prim_wad_tot=_wad_encode(seq,collect=False)
    B_wad_tot=prim_wad_tot["B"]; bpt_wad_tot=prim_wad_tot["bpt"]
    prim_grp_tot=_grp_encode(seq,collect=False)
    B_grp_tot=prim_grp_tot["B"]; bpt_grp_tot=prim_grp_tot["bpt"]
    prim_hog_tot=_hog_encode(seq,collect=False)
    B_hog_tot=prim_hog_tot["B"]; bpt_hog_tot=prim_hog_tot["bpt"]
    prim_hqx_tot=_hqx_encode(seq,collect=False)
    B_hqx_tot=prim_hqx_tot["B"]; bpt_hqx_tot=prim_hqx_tot["bpt"]
    prim_uue_tot=_uue_encode(seq,collect=False)
    B_uue_tot=prim_uue_tot["B"]; bpt_uue_tot=prim_uue_tot["bpt"]
    prim_xxe_tot=_xxe_encode(seq,collect=False)
    B_xxe_tot=prim_xxe_tot["B"]; bpt_xxe_tot=prim_xxe_tot["bpt"]
    prim_yenc_tot=_yenc_encode(seq,collect=False)
    B_yenc_tot=prim_yenc_tot["B"]; bpt_yenc_tot=prim_yenc_tot["bpt"]
    prim_base64_tot=_base64_encode(seq,collect=False)
    B_base64_tot=prim_base64_tot["B"]; bpt_base64_tot=prim_base64_tot["bpt"]
    prim_base32_tot=_base32_encode(seq,collect=False)
    B_base32_tot=prim_base32_tot["B"]; bpt_base32_tot=prim_base32_tot["bpt"]
    prim_base16_tot=_base16_encode(seq,collect=False)
    B_base16_tot=prim_base16_tot["B"]; bpt_base16_tot=prim_base16_tot["bpt"]
    prim_base85_tot=_base85_encode(seq,collect=False)
    B_base85_tot=prim_base85_tot["B"]; bpt_base85_tot=prim_base85_tot["bpt"]
    prim_base58_tot=_base58_encode(seq,collect=False)
    B_base58_tot=prim_base58_tot["B"]; bpt_base58_tot=prim_base58_tot["bpt"]
    prim_base62_tot=_base62_encode(seq,collect=False)
    B_base62_tot=prim_base62_tot["B"]; bpt_base62_tot=prim_base62_tot["bpt"]
    prim_base45_tot=_base45_encode(seq,collect=False)
    B_base45_tot=prim_base45_tot["B"]; bpt_base45_tot=prim_base45_tot["bpt"]
    prim_z85_tot=_z85_encode(seq,collect=False)
    B_z85_tot=prim_z85_tot["B"]; bpt_z85_tot=prim_z85_tot["bpt"]
    prim_base91_tot=_base91_encode(seq,collect=False)
    B_base91_tot=prim_base91_tot["B"]; bpt_base91_tot=prim_base91_tot["bpt"]
    prim_qp_tot=_qp_encode(seq,collect=False)
    B_qp_tot=prim_qp_tot["B"]; bpt_qp_tot=prim_qp_tot["bpt"]
    prim_pct_tot=_pct_encode(seq,collect=False)
    B_pct_tot=prim_pct_tot["B"]; bpt_pct_tot=prim_pct_tot["bpt"]
    prim_puny_tot=_puny_encode(seq,collect=False)
    B_puny_tot=prim_puny_tot["B"]; bpt_puny_tot=prim_puny_tot["bpt"]
    prim_utf7_tot=_utf7_encode(seq,collect=False)
    B_utf7_tot=prim_utf7_tot["B"]; bpt_utf7_tot=prim_utf7_tot["bpt"]
    prim_uesc_tot=_uesc_encode(seq,collect=False)
    B_uesc_tot=prim_uesc_tot["B"]; bpt_uesc_tot=prim_uesc_tot["bpt"]
    prim_hent_tot=_hent_encode(seq,collect=False)
    B_hent_tot=prim_hent_tot["B"]; bpt_hent_tot=prim_hent_tot["bpt"]
    prim_css_tot=_css_encode(seq,collect=False)
    B_css_tot=prim_css_tot["B"]; bpt_css_tot=prim_css_tot["bpt"]
    prim_js_tot=_js_encode(seq,collect=False)
    B_js_tot=prim_js_tot["B"]; bpt_js_tot=prim_js_tot["bpt"]
    prim_regex_tot=_regex_encode(seq,collect=False)
    B_regex_tot=prim_regex_tot["B"]; bpt_regex_tot=prim_regex_tot["bpt"]
    prim_shell_tot=_shell_encode(seq,collect=False)
    B_shell_tot=prim_shell_tot["B"]; bpt_shell_tot=prim_shell_tot["bpt"]
    prim_octal_tot=_octal_encode(seq,collect=False)
    B_octal_tot=prim_octal_tot["B"]; bpt_octal_tot=prim_octal_tot["bpt"]
    prim_hex_tot=_hex_encode(seq,collect=False)
    B_hex_tot=prim_hex_tot["B"]; bpt_hex_tot=prim_hex_tot["bpt"]
    prim_binary_tot=_binary_encode(seq,collect=False)
    B_binary_tot=prim_binary_tot["B"]; bpt_binary_tot=prim_binary_tot["bpt"]
    prim_decimal_tot=_decimal_encode(seq,collect=False)
    B_decimal_tot=prim_decimal_tot["B"]; bpt_decimal_tot=prim_decimal_tot["bpt"]
    prim_ternary_tot=_ternary_encode(seq,collect=False)
    B_ternary_tot=prim_ternary_tot["B"]; bpt_ternary_tot=prim_ternary_tot["bpt"]
    prim=_quaternary_encode(seq)
    B_quaternary=prim["B"]; bpt_quaternary=prim["bpt"]
    header_quaternary=prim["header"]; payload_quaternary=prim["payload"]
    B_brotli_tot=brotli_total_fast(seq); bpt_brotli=div(B_brotli_tot,total)
    B_deflate_tot=_deflate_total(seq); bpt_deflate=div(B_deflate_tot,total)
    B_lzss_tot=_lzss_total(seq); bpt_lzss=div(B_lzss_tot,total)
    B_lzwtot=_lzw_total(seq); bpt_lzw=div(B_lzwtot,total)
    B_lz77tot=_lz77_total(seq); bpt_lz77=div(B_lz77tot,total)
    attr_bits={a:prim["attr"].get(a,0.0) for a in freq}
    first_pos_map={}
    for _pos,_t in enumerate(seq,1):
        if _t not in first_pos_map: first_pos_map[_t]=_pos
    first_pos_map={a:first_pos_map.get(a,0) for a in freq}
    lit_count_map={a:prim["tok_contains"].get(a,0) for a in freq}
    cov_count_map={a:prim["match_cov"].get(a,0) for a in freq}
    _elems=prim["elems"]; _raw=prim["raw_elems"]
    _lits=[e for e in _raw if e["kind"]=="literal"]
    _matches=[e for e in _raw if e["kind"]=="match"]
    def _stats5(vals):
        if not vals: return [0.0,0.0,0,0,0.0]
        return [r(mean(vals)),r(q(vals,0.5)),min(vals),max(vals),
                r(pstd(vals))]
    _bsizes=prim["block_sizes"]
    _llens=_bsizes
    _mlens=list(prim["mlens"])
    _odists=list(prim["odists"])
    def _dist_rows(vals,denom):
        cnt=collections.Counter(vals)
        return [[v,cnt[v],r(div(cnt[v],denom))] for v in sorted(cnt)]
    ll_dist=_dist_rows([p[3] for p in prim["chunk_profile"]],prim["n_blocks"])
    ml_dist=_dist_rows(_mlens,len(_mlens))
    of_dist=_dist_rows(_odists,len(_odists))
    ll_class=[prim["n_short"],prim["n_long"],0,prim["n_blocks"]]
    ml_class=[sum(1 for v in _mlens if v==2),
              sum(1 for v in _mlens if v==3),
              sum(1 for v in _mlens if 4<=v<=6),
              sum(1 for v in _mlens if 7<=v<=12),
              sum(1 for v in _mlens if 13<=v<=32),
              sum(1 for v in _mlens if v>=33)]
    of_class=[sum(1 for v in _odists if v==1),
              sum(1 for v in _odists if 2<=v<=16),
              sum(1 for v in _odists if 17<=v<=64),
              sum(1 for v in _odists if 65<=v<=256),
              sum(1 for v in _odists if 257<=v<=1024),
              sum(1 for v in _odists if v>=1025)]
    _used_lit={a:c for a,c in prim["lit_counts"].items() if c>0}
    lit_top=[[a,_used_lit[a],r(div(_used_lit[a],prim["n_lit"])),
              prim["lit_lens"].get(a,0)]
             for a in sorted(_used_lit,
                             key=lambda a:(-_used_lit[a],a))[:10]]
    lit_bot=[[a,_used_lit[a],r(div(_used_lit[a],prim["n_lit"])),
              prim["lit_lens"].get(a,0)]
             for a in sorted(_used_lit,
                             key=lambda a:(_used_lit[a],a))[:10]]
    ks=sorted({k for k in (1,2,4,8,16,32,64,128,256) if k<=total}
              | ({total} if total>0 else set()))
    prefix=[]; prev=None
    for k in ks:
        vm=_quaternary_encode(seq[:k],collect=False)
        bits=vm["B"]
        cur=[float(bits),div(bits,k),div(bits,k)]
        row=[k,vm["n_elem"],bits,r(cur[1]),r(cur[2])]
        if prev is None: row+=[0.0]*6
        else:
            for a,bv in zip(cur,prev):
                row+=[r(a-bv),r(div(a,bv))]
        prefix.append(row); prev=cur
    _fixed_tot=total*clog2(n)
    _lit_only=_quaternary_encode(seq,no_matches=True,collect=False)["B"]
    savings=[[lab,tot,tot-B_quaternary,r(div(tot-B_quaternary,tot)),
              r(div(B_quaternary,tot))]
             for lab,tot in [("fixed-length",_fixed_tot),
                             ("literal-only",_lit_only),
                             ("stored",8+8*total),
                             ("bytes8",8*total)]]
    shannon_total=sum(freq[a]*sh[a] for a in freq)
    comp_totals=[("quaternary-escape",float(B_quaternary)),("ternary-escape",float(B_ternary_tot)),("decimal-escape",float(B_decimal_tot)),("binary-escape",float(B_binary_tot)),("hex-escape",float(B_hex_tot)),("octal-escape",float(B_octal_tot)),("shell-escape",float(B_shell_tot)),("regex-escape",float(B_regex_tot)),("js-escape",float(B_js_tot)),("css-escape",float(B_css_tot)),("html-entity",float(B_hent_tot)),("unicode-escape",float(B_uesc_tot)),("utf7",float(B_utf7_tot)),("punycode",float(B_puny_tot)),("percent-encoding",float(B_pct_tot)),("quoted-printable",float(B_qp_tot)),("base91",float(B_base91_tot)),("z85",float(B_z85_tot)),("base45",float(B_base45_tot)),("base62",float(B_base62_tot)),("base58",float(B_base58_tot)),("base85",float(B_base85_tot)),("base16",float(B_base16_tot)),("base32",float(B_base32_tot)),("base64",float(B_base64_tot)),("yenc",float(B_yenc_tot)),("xxe",float(B_xxe_tot)),("uue",float(B_uue_tot)),("hqx",float(B_hqx_tot)),("hog",float(B_hog_tot)),("grp",float(B_grp_tot)),("wad",float(B_wad_tot)),("pak",float(B_pak_tot)),("zoo",float(B_zoo_tot)),("arc",float(B_arc_tot)),("lha",float(B_lha_tot)),("arj",float(B_arj_tot)),("cab",float(B_cab_tot)),("rar",float(B_rar_tot)),("ar",float(B_ar_tot)),("cpio",float(B_cpio_tot)),("tar",float(B_tar_tot)),("7z",float(B_7z_tot)),("zip",float(B_zip_tot)),("zlib",float(B_zlib_tot)),("gzip",float(B_gzip_tot)),("xz",float(B_xz_tot)),("bzip2",float(B_bzip2_tot)),("lzx",float(B_lzx_tot)),("lznt1",float(B_lznt1_tot)),("lzrw",float(B_lzrw_tot)),("lzjb",float(B_lzjb_tot)),("lzf",float(B_lzf_tot)),("lzma",float(B_lzma_tot)),("lzo",float(B_lzo_tot)),("snappy",float(B_snappy_tot)),("lz4",float(B_lz4tot)),("zstd",float(B_z)),
                 ("brotli",float(B_brotli_tot)),
                 ("deflate",float(B_deflate_tot)),
                 ("lzss",float(B_lzss_tot)),("lzw",float(B_lzwtot)),
                 ("lz77",float(B_lz77tot)),
                 ("adaptive-huffman",float(B_ah)),
                 ("elias-delta",float(prim_e["totals"]["delta"])),
                 ("elias-gamma",float(prim_e["totals"]["gamma"])),
                 ("elias-omega",float(prim_e["totals"]["omega"])),
                 ("package-merge",float(pm_B)),
                 ("golomb",float(golomb_B)),
                 ("huffman",float(huff_total)),
                 ("shannon-length",float(shannon_total)),
                 ("fixed",float(total*fixed)),("bytes8",float(8*total)),
                 ("arithmetic-ideal",Lideal),
                 ("arithmetic-terminated",Lterm),
                 ("tans",float(tans_total)),("rans",float(rans_total)),
                 ("dmc",float(dmc_total)),("repair",rep_total),
                 ("ctw",float(ctw_total)),("ppm",float(ppm_total)),
                 ("bwt-mtf",float(bwt_total)),("lz78",float(lz_bits))]
    comparisons=[[lab,r(tot),r(B_quaternary-tot),r(div(B_quaternary,tot)),
                  r(tot-B_quaternary)] for lab,tot in comp_totals]
    _cov_lit=prim["cov_lit"]; _cov_match=sum(_mlens)
    core=[r(H),r(Hbits),r(div(H,math.log(10))),r(math.exp(H)),
          r(div(H,lnV)),r(1-div(H,lnV)) if lnV>0 else 0.0,r(lnV-H),
          B_quaternary,r(bpt_quaternary),r(bpt_quaternary-Hbits),
          r(div(bpt_quaternary,Hbits)),r(div(Hbits,bpt_quaternary)),
          r(B_quaternary-total*Hbits),
          header_quaternary,payload_quaternary,prim["Wlit"],
          prim["control_total"],prim["lit_payload_total"],
          prim["short_total"],prim["container_bytes"],
          r(div(header_quaternary,B_quaternary)),
          r(div(prim["control_total"],B_quaternary)),
          r(div(prim["lit_payload_total"],B_quaternary)),
          r(div(prim["short_total"],B_quaternary)),
          0.0,
          r(div(payload_quaternary,B_quaternary)),
          r(div(payload_quaternary,total)),
          prim["n_elem"],prim["n_lit_elem"],prim["n_match"],
          prim["n_short"],prim["n_long"],
          r(div(prim["n_lit_elem"],prim["n_elem"])),
          r(div(prim["n_match"],prim["n_elem"])),
          r(div(prim["n_short"],prim["n_blocks"])),
          r(div(prim["n_long"],prim["n_blocks"])),
          _cov_lit,_cov_match,r(div(_cov_lit,total)),
          r(div(_cov_match,total)),
          ll_dist,ml_dist,of_dist,ll_class,ml_class,of_class,
          lit_top,lit_bot,
          _elems[:10],_elems[-10:] if total else [],
          prefix,savings,
          [prim["dec_ok"],prim["covered"],prim["consumed"],
           B_quaternary,0],comparisons,
          _stats5(_llens),_stats5(_mlens),_stats5(_odists),
          _stats5([e["charge"] for e in _raw]),prim["chunk_profile"],prim["lb_dist"],prim["lh_dist"],prim["ls_dist"],prim["extra_dist"],prim["main_len_dist"],prim["len_len_dist"],prim["distinct_main"],prim["distinct_len"],prim["lit_main_total"],prim["match_main_total"],prim["extra_total"]]
    def variant_row_quaternary(label,tokens,**kw):
        vm=_quaternary_encode(tokens,**kw)
        return [label,vm["N"],vm["V"],vm["B"],r(vm["bpt"]),
                vm["header"],vm["payload"],
                r(vm["bpt"]-bpt_quaternary),r(div(vm["bpt"],bpt_quaternary)),
                vm["dec_ok"],vm["n_elem"],vm["n_lit_elem"],
                vm["n_match"],vm["n_short"],vm["n_long"]]
    variants=[]
    variants.append(variant_row_quaternary("line-76",seq,fmt="line76"))
    variants.append(variant_row_quaternary("line-72",seq,fmt="line72"))
    variants.append(variant_row_quaternary("no-wrapping",seq,fmt="nowrap"))
    variants.append(variant_row_quaternary("escape-boundary-60",seq,fmt="escape-boundary"))
    variants.append(variant_row_quaternary("minimal-quaternary",seq,fmt="minimal"))
    variants.append(variant_row_quaternary("ternary-escape",seq,fmt="tern"))
    variants.append(variant_row_quaternary("decimal-escape",seq,fmt="two"))
    variants.append(variant_row_quaternary("decimal-entity",seq,fmt="decent"))
    variants.append(variant_row_quaternary("binary-escape",seq,fmt="lowercase"))
    variants.append(variant_row_quaternary("hex-escape",seq,fmt="xesc"))
    variants.append(variant_row_quaternary("octal-escape",seq,fmt="octal"))
    variants.append(variant_row_quaternary("shell-escape",seq,fmt="shell"))
    variants.append(variant_row_quaternary("regex-escape",seq,fmt="regex"))
    variants.append(variant_row_quaternary("js-escape",seq,fmt="js"))
    variants.append(variant_row_quaternary("css-escape",seq,fmt="css"))
    variants.append(variant_row_quaternary("html-entity",seq,fmt="hent"))
    variants.append(variant_row_quaternary("chr-printable-literal",seq,fmt="direct"))
    variants.append(variant_row_quaternary("double-sha256-checksum",seq,fmt="check"))
    variants.append(variant_row_quaternary("lf-line-endings",seq,fmt="lf"))
    variants.append(variant_row_quaternary("longer-label",seq,fmt="longlabel"))
    variants.append(variant_row_quaternary("no-header-footer",seq,fmt="no-header-footer"))
    variants.append(variant_row_quaternary("header-footer-excluded",seq,header_footer_excluded=True))
    variants.append(variant_row_quaternary("crlfs-excluded",seq,crlfs_excluded=True))
    variants.append(variant_row_quaternary("container-excluded",seq,container_excluded=True))
    variants.append(variant_row_quaternary("data-8bit-symbols",seq,data_mode="8bit"))
    variants.append(variant_row_quaternary("data-utf8-newline",seq,data_mode="utf8"))
    variants.append(variant_row_quaternary("data-dict-plus-stream",seq,data_mode="dict"))
    variants.append(variant_row_quaternary("reversed",list(reversed(seq))))
    variants.append(variant_row_quaternary("hapax-merged",
        [(chr(0)+"hapax" if freq[t]==1 else t) for t in seq]))
    variants.append(variant_row_quaternary("hapax-removed",
                                       [t for t in seq if freq[t]>=2]))
    variants.append(variant_row_quaternary("dis-merged",
        [(chr(0)+"dis" if freq[t]<2 else t) for t in seq]))
    for cap in (2,3,5):
        seen_c=collections.Counter(); toks2=[]
        for t in seq:
            seen_c[t]+=1
            toks2.append(t if seen_c[t]<=cap else chr(0)+"overflow")
        variants.append(variant_row_quaternary(f"cap-{cap}-overflow",toks2))
    half=total//2
    variants.append(variant_row_quaternary("first-half",seq[:half]))
    variants.append(variant_row_quaternary("second-half",seq[half:]))
    variants.append(variant_row_quaternary("even-positions",seq[0::2]))
    variants.append(variant_row_quaternary("odd-positions",seq[1::2]))
    nv_rows=[]
    for lab,Nx in [("N-half",total/2),("N-double",2*total)]:
        val=div(B_quaternary,Nx)
        nv_rows.append([lab,r(val),r(val-bpt_quaternary),
                        r(div(val,bpt_quaternary))])
    for lab,Vx in [("V=V1-literal-width",V1),
                   ("V=V-V1-literal-width",n-V1)]:
        Wx=max(1,clog2(Vx))
        tot=header_quaternary+Wx*prim["n_lit_elem"]+prim["match_main_total"]
        nv_rows.append([lab,r(float(tot)),r(tot-B_quaternary),
                        r(div(tot,B_quaternary))])
    sens=[]
    if V1>0:
        hap=sorted(v for v,f in freq.items() if f==1)[0]
        sens.append(variant_row_quaternary(
            "drop-one-hapax-type",[t for t in seq if t!=hap]))
    else:
        sens.append(variant_row_quaternary("drop-one-hapax-type",list(seq)))
    dup=[]
    for t in seq:
        dup.append(t)
        if freq[t]==1: dup.append(t)
    sens.append(variant_row_quaternary("duplicate-hapax-occurrences",dup))
    B_pm=B_quaternary; bpt0=bpt_quaternary
    # comparators (entropy/richness as previously defined)
    def sgt_q(fr):
        N=sum(fr.values()); vk=collections.Counter(fr.values())
        obs=sorted(k for k in vk if k>=1 and vk[k]>0)
        pts=[k for k in obs if k<=10]; Zmap={}
        for i,k in enumerate(obs):
            qq=obs[i-1] if i>0 else 0
            tt=obs[i+1] if i+1<len(obs) else 2*k-qq
            Zmap[k]=2*vk[k]/(tt-qq) if tt>qq else 0.0
        xs=[math.log(k) for k in pts]
        ys=[math.log(Zmap[k]) if Zmap[k]>0 else 0.0 for k in pts]
        if len(pts)>=2:
            mx=mean(xs); my=mean(ys); den=sum((x-mx)**2 for x in xs)
            b=sum((x-mx)*(y-my) for x,y in zip(xs,ys))/den if den>0 else 0.0
            a=my-b*mx
        elif len(pts)==1: b=0.0; a=ys[0]
        else: b=0.0; a=0.0
        p0=div(vk.get(1,0),N)
        fs={v:(f+1)*(1+1/f)**b for v,f in fr.items()}; sfs=sum(fs.values())
        qmap={v:((1-p0)*fs[v]/sfs if sfs>0 else 0.0) for v in fr}
        Hx=entropy_p(list(qmap.values()))
        Hfull=Hx+(-p0*math.log(p0/vk.get(1,0))
                   if p0>0 and vk.get(1,0)>0 else 0.0)
        return qmap,Hx,Hfull,p0
    qsgt,Hsgt,Hfull_sgt,p0_sgt=sgt_q(freq)
    _,qkn,Hkn=kn(freq,0.75)
    Hmkn=mkn(freq)[9]
    def adaptive(tokens,alpha,Vx):
        if not tokens or Vx<=0: return 0.0
        counts={}; A=0.0
        for t,tok in enumerate(tokens):
            A+=-math.log((counts.get(tok,0)+alpha)/(t+alpha*Vx),2)
            counts[tok]=counts.get(tok,0)+1
        return A
    adapt_pt=div(adaptive(seq,0.5,n),total)
    def richness(V,V1x,V2x,fr,N):
        Cx=1-div(V1x,N) if N>0 else 0.0
        Sc=V+(V1x*V1x/(2*V2x) if V2x>0 else V1x*(V1x-1)/2)
        Sbc=V+V1x*(V1x-1)/(2*(V2x+1))
        jack1=V+V1x*(N-1)/N if N>0 else float(V)
        jack2=V+V1x*(2*N-3)/N-V2x*(N-2)**2/(N*(N-1)) if N>1 else float(V)
        boot=V+sum((1-div(f,N))**N for f in fr.values()) if N>0 else float(V)
        GT=div(V,Cx) if Cx>0 else float(V)
        lamz=div(2*V2x,V1x); qz=1-math.exp(-lamz) if lamz>0 else 0.0
        Sz=V/qz if qz>0 else float(V)
        Vkx=vk_of(fr)
        A10=sum(k*Vkx[k] for k in range(1,11))
        B10=sum(k*(k-1)*Vkx[k] for k in range(1,11))
        Scb=V+(A10*A10/B10 if B10>0 else 0.0)
        P=sum(f*(f-1) for f in fr.values())
        if Cx<=0: Scl=float(V)
        else:
            g2raw=(V/Cx)*P/(N*(N-1))-1 if N>1 else 0.0
            Scl=V/Cx+N*(1-Cx)/Cx*max(g2raw,0.0)
        U10=sum(((-1)**(k+1))*Vkx[k] for k in range(1,11)); S10=V+U10
        return [Sc,Sbc,jack1,jack2,boot,GT,Sz,Scb,Scl,S10,S10]
    rich=richness(n,V1,V2,freq,total)
    marg=div(n-1,math.log(total)) if total>1 else 0.0
    menh=div(n,math.sqrt(total)) if total>0 else 0.0
    Hwb,Hfull_wb=wb(freq); Hnsb=nsb_H(freq)
    Hmm=H+div(n-1,2*total); B1=div(n-1,2*total)
    sinv=sum(div(total,f) for f in freq.values()) if total>0 else 0.0
    B2=(1/(12*total*total))*(1-sinv) if total>0 else 0.0
    Hpt=H+B1+B2
    Hg=(math.log(total)-sum(f*G(f) for f in freq.values())/total) if total>0 else 0.0
    Hhs=hs(freq)
    C=1-div(V1,total) if total>0 else 0.0
    Hcs=0.0
    for f in freq.values():
        qq=C*div(f,total); d=1-(1-qq)**total if total>0 else 0.0
        if qq>0 and d>0: Hcs+=-qq*math.log(qq)/d
    if total>0 and n>0:
        M2=sum(p*(math.log(p)**2) for p in ps.values())
        Acoef=M2-H*H; Var=Acoef/total+(n-1)/(2*total*total)
        sd_b=math.sqrt(Var) if Var>0 else 0.0
    else:
        Var=sd_b=0.0
    if total>1:
        avg=sum(f*entropy({**freq,v:f-1}) if f>1 else
                f*entropy({x:fx for x,fx in freq.items() if x!=v})
                for v,f in freq.items())/total
        Hjack=total*H-(total-1)*avg
    else:
        Hjack=H
    BP=div(max(freq.values()),total) if freq else 0.0
    renyi2=-math.log(S2) if S2>0 else 0.0
    Hpk=dirichlet_H(freq,div(1,n)); Hl=dirichlet_H(freq,1.0)
    Hj=dirichlet_H(freq,0.5)
    Hww=dirichlet_H(freq,div(1,math.sqrt(total)) if total>0 else 0.0)
    Hsb=sb(freq,5,0.4)[1]; Hkatz=katz(freq,5,0.75)[1]; Hjm=jm(freq,0.1)[1]
    ent_comp=[Hsgt,Hfull_sgt,Hsb,Hkatz,Hjm,Hkn,Hmkn,Hwb,Hfull_wb,Hpk,Hl,Hj,
              Hww,Hnsb,Hmm,Hpt,Hg,Hhs,Hcs,Hjack,renyi2]
    rich_all=rich+[marg,menh,div(n,total)]
    comparators=([r(bpt_quaternary),r(bpt_ternary_tot),r(bpt_decimal_tot),r(bpt_binary_tot),r(bpt_hex_tot),r(bpt_octal_tot),r(bpt_shell_tot),r(bpt_regex_tot),r(bpt_js_tot),r(bpt_css_tot),r(bpt_hent_tot),r(bpt_uesc_tot),r(bpt_utf7_tot),r(bpt_puny_tot),r(bpt_pct_tot),r(bpt_qp_tot),r(bpt_base91_tot),r(bpt_z85_tot),r(bpt_base45_tot),r(bpt_base62_tot),r(bpt_base58_tot),r(bpt_base85_tot),r(bpt_base16_tot),r(bpt_base32_tot),r(bpt_base64_tot),r(bpt_yenc_tot),r(bpt_xxe_tot),r(bpt_uue_tot),r(bpt_hqx_tot),r(bpt_hog_tot),r(bpt_grp_tot),r(bpt_wad_tot),r(bpt_pak_tot),r(bpt_zoo_tot),r(bpt_arc_tot),r(bpt_lha_tot),r(bpt_arj_tot),r(bpt_cab_tot),r(bpt_rar_tot),r(bpt_ar),r(bpt_cpio),r(bpt_tar),r(bpt_7z),r(bpt_zip),r(bpt_zlib),r(bpt_gzip),r(bpt_xz_tot),r(bpt_bzip2_tot),r(bpt_lzx_tot),r(bpt_lznt1_tot),r(bpt_lzrw_tot),r(bpt_lzjb_tot),r(bpt_lzf_tot),r(bpt_lzma_tot),r(bpt_lzo_tot),r(bpt_snappy_tot),r(bpt_lz4),r(bpt_z),r(bpt_brotli),r(bpt_deflate),r(bpt_lzss),r(bpt_lzw),r(bpt_lz77),r(bpt_ah),r(prim_e["bpts"]["delta"]),r(prim_e["bpts"]["gamma"]),r(prim_e["bpts"]["omega"]),r(pm_bpt),r(golomb_bpt),golomb_m,r(tans_bpt),_tans["E"],r(rans_bpt),_rans["E"],r(dmc_bpt),dmc_states,r(rep_bpt),r(rep_Gn),r(ctw_bpt),r(ppm_bpt),r(ppm_esc_pt),r(bwt_bpt),r(bwt_RM),r(lz_bpt),r(lz_norm),r(Lhuff),r(Lhuff-Hbits),r(exp_sh),fixed,
                  r(div(Lideal,total)),r(div(Lterm,total)),r(adapt_pt)]
                 +[r(x) for x in ent_comp]
                 +[r(sd_b),r(Var),r(S2),r(1-S2),r(BP)]
                 +[r(x) for x in rich_all])
    ent_bits=[x/LN2 for x in ent_comp]; sd_bits=sd_b/LN2
    pairs_vs=([r(x-Hbits) for x in ent_bits]+[r(div(x,Hbits)) for x in ent_bits]
              +[r(x-bpt0) for x in ent_bits]
              +[r(div(x,bpt0)) for x in ent_bits]
              +[r(div(x-Hbits,sd_bits)) for x in ent_bits]
              +[r(div(x-bpt0,sd_bits)) for x in ent_bits]
              +[r(x-math.exp(H)) for x in rich_all]
              +[r(div(x,math.exp(H))) for x in rich_all]
              +[r(x-2.0**bpt0) for x in rich_all]
              +[r(div(x,2.0**bpt0)) for x in rich_all])
    shares=[r(div(V1,n)),r(div(V2,n)),r(div(n-V1,n)),r(div(V1,total)),
            r(div(2*V2,total))]

    indices=[core,[variants,nv_rows],sens,comparators,pairs_vs,shares]
    total_ideal=B_pm
    spectrum=[]; cum=[0,0,0.0,0.0]
    for k in range(1,11):
        v=Vk[k]; vs=[x for x,f in freq.items() if f==k]
        p=div(k,total)
        term=v*p*(-math.log(p)) if p>0 else 0.0
        db=sum(attr_bits[x] for x in vs)
        cum[0]+=v; cum[1]+=k*v; cum[2]+=term; cum[3]+=db
        spectrum.append([k,v,r(div(v,n)),r(div(k*v,total)),r(div(cum[0],n)),
                         r(div(cum[1],total)),r(div(term,H)),r(div(cum[2],H)),
                         r(div(db,total_ideal)),r(div(cum[3],total_ideal)),
                         r(div(db,k*v)),r(div(sum(first_pos_map[x] for x in vs),v))])
    gt_ids=[x for x,f in freq.items() if f>10]
    gt=[freq[x] for x in gt_ids]; v_gt=len(gt); tok_gt=sum(gt)
    term_gt=sum(div(f,total)*(-math.log(div(f,total))) for f in gt)
    db_gt=sum(attr_bits[x] for x in gt_ids)
    spectrum.append([">10",v_gt,r(div(v_gt,n)),r(div(tok_gt,total)),
                     r(div(cum[0]+v_gt,n)),r(div(cum[1]+tok_gt,total)),
                     r(div(term_gt,H)),r(div(cum[2]+term_gt,H)),
                     r(div(db_gt,total_ideal)),
                     r(div(cum[3]+db_gt,total_ideal)),
                     r(div(db_gt,tok_gt)),
                     r(div(sum(first_pos_map[x] for x in gt_ids),v_gt))])
    singletons=sorted(v for v,f in freq.items() if f==1)
    exactly_two=sorted(v for v,f in freq.items() if f==2)
    eligible_ids=sorted(v for v,f in freq.items() if f>=3)
    def seq_quantities(tokens):
        fr=collections.Counter(tokens); Hb=entropy(fr)/LN2
        Bx=quaternary_total_fast(tokens)
        return Hb,div(Bx,len(tokens)),Bx
    per_id=[]
    for v in eligible_ids:
        f=freq[v]; p=div(f,total)
        term=-p*math.log(p) if p>0 else 0.0
        si=-math.log(p,2) if p>0 else 0.0
        tot=attr_bits[v]
        idx=seq.index(v); loo_tokens=seq[:idx]+seq[idx+1:]
        lot_tokens=[t for t in seq if t!=v]
        Hb1,bpt1,L1=seq_quantities(loo_tokens)
        Hb2,bpt2,L2=seq_quantities(lot_tokens)
        per_id.append([v,f,r(p),r(si),r(term),r(div(term,H)),
                       lit_count_map[v],cov_count_map[v],r(tot),r(div(tot,B_pm)),
                       r(Hb1),r(Hb1-Hbits),r(div(Hb1,Hbits)),
                       r(bpt1),r(bpt1-bpt0),r(div(bpt1,bpt0)),L1,
                       r(Hb2),r(Hb2-Hbits),r(div(Hb2,Hbits)),
                       r(bpt2),r(bpt2-bpt0),r(div(bpt2,bpt0)),L2])
    agg=[len(per_id),agg4([p[21] for p in per_id]),
         agg4([p[14] for p in per_id])]
    bands=[sorted(p[0] for p in per_id if p[21]<-0.1),
           sorted(p[0] for p in per_id if -0.1<=p[21]<-0.01),
           sorted(p[0] for p in per_id if -0.01<=p[21]<0),
           sorted(p[0] for p in per_id if 0<=p[21]<0.01),
           sorted(p[0] for p in per_id if 0.01<=p[21]<0.1),
           sorted(p[0] for p in per_id if p[21]>=0.1)]
    top_elig=[[p[0],p[1],p[3],p[6],p[7],p[21],p[14]]
              for p in sorted(per_id,key=lambda p:(-p[1],p[0]))[:10]]
    bot_elig=[[p[0],p[1],p[3],p[6],p[7],p[21],p[14]]
              for p in sorted(per_id,key=lambda p:(p[1],p[0]))[:10]]
    ttr=r(div(n,total))
    if n==0 or total==0:
        return (indices,spectrum,per_id,singletons,exactly_two,eligible_ids,
                [len(singletons),len(exactly_two),len(eligible_ids)],agg,bands,
                [len(b) for b in bands],top_elig,bot_elig,ttr,0.0,0.0,0.0,
                [[],[],[]],[0,0,0],[0.0,0.0,0.0])
    fs=sorted(freq.values())
    lists=[sorted(v for v,f in freq.items() if f>mu),
           sorted(v for v,f in freq.items() if f==mu),
           sorted(v for v,f in freq.items() if f<mu)]
    desc=sorted(fs,reverse=True)
    top=[r(sum(desc[:min(kk,n)])/total) for kk in (1,5,10)]
    return (indices,spectrum,per_id,singletons,exactly_two,eligible_ids,
            [len(singletons),len(exactly_two),len(eligible_ids)],agg,bands,
            [len(b) for b in bands],top_elig,bot_elig,ttr,r(mu),r(q(fs,0.5)),
            r(pstd(fs,mu)),lists,[len(l) for l in lists],top)


def _ids():
    tree=ast.parse(TARGET.read_text()); out=[]
    for idx,node in enumerate(ast.walk(tree)):
        v=None
        if isinstance(node,ast.Name): v=node.id
        elif isinstance(node,ast.arg): v=node.arg
        elif isinstance(node,(ast.FunctionDef,ast.AsyncFunctionDef,ast.ClassDef)): v=node.name
        elif isinstance(node,ast.Attribute): v=node.attr
        elif isinstance(node,ast.keyword) and node.arg is not None: v=node.arg
        if v is not None:
            out.append((getattr(node,"lineno",0),getattr(node,"col_offset",0),idx,v))
    return [v for _,_,_,v in sorted(out)]


class TestLogTriageIdentQuaternaryEscape(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.seq=_ids(); cls.freq=collections.Counter(cls.seq)
        (cls.indices,cls.spectrum,cls.per_id,cls.singletons,
         cls.exactly_two,cls.eligible_ids,cls.elig_counts,cls.agg,cls.bands,
         cls.band_counts,cls.top_elig,cls.bot_elig,cls.ttr,cls.mean,
         cls.median,cls.pop_std,cls.lists,cls.counts,
         cls.top_shares)=_profile(cls.seq,cls.freq)

    def test_totals(self):
        self.assertEqual(len(self.seq), 1063)
        self.assertEqual(len(self.freq), 207)
        self.assertEqual(max(self.freq.values()), 35)
        self.assertEqual(sorted(v for v in self.freq if self.freq[v]==35), ['r'])
        self.assertEqual(min(self.freq.values()), 1)
        self.assertEqual(sorted(v for v in self.freq if self.freq[v]==1), ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.ttr, 0.194731890875)
        self.assertEqual(self.mean, 5.135265700483)
        self.assertEqual(self.median, 3.0)
        self.assertEqual(self.pop_std, 5.387502338853)
        self.assertEqual(self.top_shares, [0.032925682032, 0.13640639699, 0.222953904045])

    def test_rankings(self):
        ranked=sorted(self.freq.items(),key=lambda kv:(-kv[1],kv[0]))
        bottom=sorted(self.freq.items(),key=lambda kv:(kv[1],kv[0]))
        self.assertEqual(ranked[:10], [('r', 35), ('triage', 31), ('int', 29), ('str', 26), ('thresholds', 24), ('anomalies', 22), ('float', 20), ('path', 19), ('DataError', 16), ('append', 15)])
        self.assertEqual(bottom[:10], [('ArgumentParser', 1), ('DictReader', 1), ('Error', 1), ('Exception', 1), ('JSONDecodeError', 1), ('TemporaryDirectory', 1), ('TypeError', 1), ('__doc__', 1), ('__file__', 1), ('__name__', 1)])
        self.assertEqual(dict(sorted(collections.Counter(self.freq.values()).items())), {1: 38, 2: 40, 3: 27, 4: 23, 5: 17, 6: 8, 7: 18, 8: 5, 9: 7, 10: 3, 11: 1, 12: 3, 13: 2, 14: 5, 15: 1, 16: 1, 19: 1, 20: 1, 22: 1, 24: 1, 26: 1, 29: 1, 31: 1, 35: 1})
        self.assertEqual(self.lists, [['DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'Thresholds', 'add_argument', 'anomalies', 'append', 'args', 'breach', 'burst_rows', 'c', 'check', 'checks', 'closure', 'closure_fail_mm', 'closure_warn_mm', 'cubes', 'current', 'd', 'default', 'directory', 'entry', 'float', 'frozen', 'get', 'i', 'int', 'join', 'len', 'lines', 'list', 'main', 'max_saturation_pct', 'missed', 'missed_pick', 'name', 'outcome', 'parser', 'path', 'r', 'raw', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'seed', 'self', 'stale_gap_factor', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'type', 'value', 'verified'], [], ['ArgumentParser', 'DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DictReader', 'Error', 'Exception', 'FROZEN_COLUMNS', 'JSONDecodeError', 'OSError', 'REQUIRED_COLUMNS', 'TORQUE_COLUMNS', 'TemporaryDirectory', 'TypeError', 'UnicodeDecodeError', 'ValueError', '__doc__', '__file__', '__name__', '_parse_finite', '_runs', '_write_fixture', 'a', 'abs', 'action', 'all', 'any', 'argparse', 'argv', 'asdict', 'b', 'bad', 'beside_script', 'bool', 'burst', 'cl', 'classify', 'clean', 'closure_breach_episodes', 'closure_breach_rows', 'closure_max_mm', 'closure_warn_rows', 'column', 'csv', 'dataclass', 'default_factory', 'deltas', 'description', 'detail', 'dict', 'dumps', 'encoding', 'enumerate', 'events', 'exc', 'exists', 'exit', 'failed', 'field', 'fieldnames', 'file', 'final', 'final_outside_box', 'flag', 'flags', 'frozen_rows', 'gap_limit', 'handle', 'help', 'indent', 'index', 'is_dir', 'isfinite', 'isinstance', 'isolated', 'json', 'key', 'kwargs', 'lengths', 'loads', 'map', 'math', 'max', 'median', 'missing', 'missing_events', 'nargs', 'newline', 'object', 'ok', 'open', 'parent', 'parse_args', 'parse_seeds', 'part', 'payload', 'pose', 'positive', 'previous', 'print', 'property', 'range', 'read_text', 'reader', 'render_text', 'resolve', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seeds', 'self_test', 'sorted_count', 'split', 'splitlines', 'stale', 'stale_frozen_rows', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'statistics', 'stderr', 'strip', 'sys', 't', 'tau', 'tempfile', 'tmp', 'triage_control_log', 'triage_result_json', 'triage_seed', 'tuple', 'unsorted', 'v', 'validate', 'values', 'verdict', 'warn_only', 'write_text', 'zip']])
        self.assertEqual(self.counts, [62, 0, 145])
        self.assertEqual(self.seq[:10], ['DEFAULT_TORQUE_CAP', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_BURST_ROWS', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'TORQUE_COLUMNS', 'FROZEN_COLUMNS', 'REQUIRED_COLUMNS', 'TORQUE_COLUMNS'])
        self.assertEqual(self.seq[-10:], ['thresholds', 'any', 'anomalies', 'r', 'r', 'results', '__name__', 'exit', 'sys', 'main'])

    def test_indices(self):
        self.assertEqual(self.indices, [[4.940368146358, 7.127444624916, 2.145574624534, 139.821714941096, 0.926425776022, 0.073574223978, 0.392350646908, 53072, 49.926622765757, 42.799178140841, 7.004841902416, 0.142758396825, 45495.52636371437, 44568, 8504, 8, 44568, 0, 0, [[27, 2, 0, 1063, 6378, 64, 200, 25, 2, 6634, 100, 1063, 8504, 0, 99, 1063], [64, 'IDENTIFIERS', 29, 27, 6378, 1063, 100, 1063, 6634, 0, 1063, 1117, 99, 64, 63.78, 2, 0, [64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 64, 42], [1117, 1009, 1204, 922], 0, [[4252], '']], 1063, 6634, 100, 6378, 1063, 0, 8504, 1, [29, 6578, 27], [64, 'IDENTIFIERS', 1063], 'IDENTIFIERS', 1063, 0, 1, 0, [1063], 0, 0, 'quaternary-escape'], 0.839764847754, 0.839764847754, 0.0, 0.0, 0.0, 0.160235152246, 8.0, 1063, 1063, 0, 0, 0, 1.0, 0.0, 0.0, 0.0, 1063, 0, 1.0, 0.0, [[1063, 1, 1.0]], [], [], [0, 0, 0, 1], [0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0], [['r', 35, 0.032925682032, 8], ['triage', 31, 0.029162746943, 8], ['int', 29, 0.027281279398, 8], ['str', 26, 0.024459078081, 8], ['thresholds', 24, 0.022577610536, 8], ['anomalies', 22, 0.020696142992, 8], ['float', 20, 0.018814675447, 8], ['path', 19, 0.017873941675, 8], ['DataError', 16, 0.015051740357, 8], ['append', 15, 0.014111006585, 8]], [['ArgumentParser', 1, 0.000940733772, 8], ['DictReader', 1, 0.000940733772, 8], ['Error', 1, 0.000940733772, 8], ['Exception', 1, 0.000940733772, 8], ['JSONDecodeError', 1, 0.000940733772, 8], ['TemporaryDirectory', 1, 0.000940733772, 8], ['TypeError', 1, 0.000940733772, 8], ['__doc__', 1, 0.000940733772, 8], ['__file__', 1, 0.000940733772, 8], ['__name__', 1, 0.000940733772, 8]], [[1, 'DEFAULT_TORQUE_CAP', 6, 8], [2, 'DEFAULT_CLOSURE_WARN_MM', 3, 16], [3, 'DEFAULT_CLOSURE_FAIL_MM', 2, 24], [4, 'DEFAULT_BURST_ROWS', 1, 32], [5, 'DEFAULT_MAX_SATURATION_PCT', 4, 40], [6, 'DEFAULT_STALE_GAP_FACTOR', 5, 48], [7, 'TORQUE_COLUMNS', 19, 56], [8, 'FROZEN_COLUMNS', 11, 64], [9, 'REQUIRED_COLUMNS', 16, 72], [10, 'TORQUE_COLUMNS', 19, 80]], [[1054, 'thresholds', 187, 8432], [1055, 'any', 37, 8440], [1056, 'anomalies', 36, 8448], [1057, 'r', 145, 8456], [1058, 'r', 145, 8464], [1059, 'results', 153, 8472], [1060, '__name__', 27, 8480], [1061, 'exit', 83, 8488], [1062, 'sys', 182, 8496], [1063, 'main', 116, 8504]], [[1, 1, 512, 512.0, 512.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0], [2, 2, 512, 256.0, 256.0, 0.0, 1.0, -256.0, 0.5, -256.0, 0.5], [4, 4, 512, 128.0, 128.0, 0.0, 1.0, -128.0, 0.5, -128.0, 0.5], [8, 8, 608, 76.0, 76.0, 96.0, 1.1875, -52.0, 0.59375, -52.0, 0.59375], [16, 16, 848, 53.0, 53.0, 240.0, 1.394736842105, -23.0, 0.697368421053, -23.0, 0.697368421053], [32, 32, 1440, 45.0, 45.0, 592.0, 1.698113207547, -8.0, 0.849056603774, -8.0, 0.849056603774], [64, 64, 2832, 44.25, 44.25, 1392.0, 1.966666666667, -0.75, 0.983333333333, -0.75, 0.983333333333], [128, 128, 5200, 40.625, 40.625, 2368.0, 1.83615819209, -3.625, 0.918079096045, -3.625, 0.918079096045], [256, 256, 11536, 45.0625, 45.0625, 6336.0, 2.218461538462, 4.4375, 1.109230769231, 4.4375, 1.109230769231], [1063, 1063, 53072, 49.926622765757, 49.926622765757, 41536.0, 4.600554785021, 4.864122765757, 1.107941697992, 4.864122765757, 1.107941697992]], [['fixed-length', 8504, -44568, -5.24082784572, 6.24082784572], ['literal-only', 53072, 0, 0.0, 1.0], ['stored', 8512, -44560, -5.234962406015, 6.234962406015], ['bytes8', 8504, -44568, -5.24082784572, 6.24082784572]], [True, 1063, 53072, 53072, 0], [['quaternary-escape', 53072.0, 0.0, 1.0, 0.0], ['ternary-escape', 70608.0, -17536.0, 0.751642873329, 17536.0], ['decimal-escape', 44312.0, 8760.0, 1.197689113558, -8760.0], ['binary-escape', 88160.0, -35088.0, 0.601996370236, 35088.0], ['hex-escape', 35536.0, 17536.0, 1.493471409275, -17536.0], ['octal-escape', 35536.0, 17536.0, 1.493471409275, -17536.0], ['shell-escape', 79384.0, -26312.0, 0.6685478182, 26312.0], ['regex-escape', 61848.0, -8776.0, 0.858103738197, 8776.0], ['js-escape', 61848.0, -8776.0, 0.858103738197, 8776.0], ['css-escape', 61848.0, -8776.0, 0.858103738197, 8776.0], ['html-entity', 61848.0, -8776.0, 0.858103738197, 8776.0], ['unicode-escape', 53072.0, 0.0, 1.0, 0.0], ['utf7', 23864.0, 29208.0, 2.223935635267, -29208.0], ['punycode', 13464.0, 39608.0, 3.941770647653, -39608.0], ['percent-encoding', 21304.0, 31768.0, 2.491175366128, -31768.0], ['quoted-printable', 18768.0, 34304.0, 2.82779198636, -34304.0], ['base91', 11248.0, 41824.0, 4.718349928876, -41824.0], ['z85', 11424.0, 41648.0, 4.645658263305, -41648.0], ['base45', 13608.0, 39464.0, 3.900058788948, -39464.0], ['base62', 12240.0, 40832.0, 4.335947712418, -40832.0], ['base58', 12424.0, 40648.0, 4.271732131359, -40648.0], ['base85', 11416.0, 41656.0, 4.648913805186, -41656.0], ['base16', 18000.0, 35072.0, 2.948444444444, -35072.0], ['base32', 14512.0, 38560.0, 3.657111356119, -38560.0], ['base64', 12176.0, 40896.0, 4.358738501971, -40896.0], ['yenc', 9320.0, 43752.0, 5.694420600858, -43752.0], ['xxe', 12000.0, 41072.0, 4.422666666667, -41072.0], ['uue', 12000.0, 41072.0, 4.422666666667, -41072.0], ['hqx', 12376.0, 40696.0, 4.288299935359, -40696.0], ['hog', 8696.0, 44376.0, 6.103035878565, -44376.0], ['grp', 8760.0, 44312.0, 6.058447488584, -44312.0], ['wad', 8728.0, 44344.0, 6.080659945005, -44344.0], ['pak', 9112.0, 43960.0, 5.82440737489, -43960.0], ['zoo', 9224.0, 43848.0, 5.753686036427, -43848.0], ['arc', 8752.0, 44320.0, 6.063985374771, -44320.0], ['lha', 8816.0, 44256.0, 6.019963702359, -44256.0], ['arj', 9416.0, 43656.0, 5.636363636364, -43656.0], ['cab', 9144.0, 43928.0, 5.804024496938, -43928.0], ['rar', 8912.0, 44160.0, 5.955116696589, -44160.0], ['ar', 9056.0, 44016.0, 5.860424028269, -44016.0], ['cpio', 12288.0, 40784.0, 4.319010416667, -40784.0], ['tar', 81920.0, -28848.0, 0.6478515625, 28848.0], ['7z', 9320.0, 43752.0, 5.694420600858, -43752.0], ['zip', 8688.0, 44384.0, 6.108655616943, -44384.0], ['zlib', 7776.0, 45296.0, 6.825102880658, -45296.0], ['gzip', 7872.0, 45200.0, 6.741869918699, -45200.0], ['xz', 8960.0, 44112.0, 5.923214285714, -44112.0], ['bzip2', 8261.0, 44811.0, 6.424403825203, -44811.0], ['lzx', 7973.0, 45099.0, 6.656465571303, -45099.0], ['lznt1', 8752.0, 44320.0, 6.063985374771, -44320.0], ['lzrw', 8736.0, 44336.0, 6.075091575092, -44336.0], ['lzjb', 8736.0, 44336.0, 6.075091575092, -44336.0], ['lzf', 8280.0, 44792.0, 6.409661835749, -44792.0], ['lzma', 9893.0, 43179.0, 5.364601233195, -43179.0], ['lzo', 8368.0, 44704.0, 6.342256214149, -44704.0], ['snappy', 8264.0, 44808.0, 6.422071636012, -44808.0], ['lz4', 8368.0, 44704.0, 6.342256214149, -44704.0], ['zstd', 8464.0, 44608.0, 6.270321361059, -44608.0], ['brotli', 11085.0, 41987.0, 4.787731168245, -41987.0], ['deflate', 7977.0, 45095.0, 6.653127742259, -45095.0], ['lzss', 8198.0, 44874.0, 6.473774091242, -44874.0], ['lzw', 8451.0, 44621.0, 6.279966867826, -44621.0], ['lz77', 8198.0, 44874.0, 6.473774091242, -44874.0], ['adaptive-huffman', 9051.0, 44021.0, 5.86366147387, -44021.0], ['elias-delta', 9832.0, 43240.0, 5.39788445891, -43240.0], ['elias-gamma', 10489.0, 42583.0, 5.059776909143, -42583.0], ['elias-omega', 11008.0, 42064.0, 4.821220930233, -42064.0], ['package-merge', 7606.0, 45466.0, 6.977649224297, -45466.0], ['golomb', 7701.0, 45371.0, 6.891572523049, -45371.0], ['huffman', 7606.0, 45466.0, 6.977649224297, -45466.0], ['shannon-length', 8237.0, 44835.0, 6.443122496054, -44835.0], ['fixed', 8504.0, 44568.0, 6.24082784572, -44568.0], ['bytes8', 8504.0, 44568.0, 6.24082784572, -44568.0], ['arithmetic-ideal', 7576.473636285627, 45495.52636371437, 7.004841902416, -45495.52636371437], ['arithmetic-terminated', 7578.473636285627, 45493.52636371437, 7.002993286919, -45493.52636371437], ['tans', 7594.0, 45478.0, 6.98867526995, -45478.0], ['rans', 7608.0, 45464.0, 6.975814931651, -45464.0], ['dmc', 11801.153584620093, 41270.84641537991, 4.497187467263, -41270.84641537991], ['repair', 8748.0, 44324.0, 6.066758116141, -44324.0], ['ctw', 7756.550548993906, 45315.44945100609, 6.842216738584, -45315.44945100609], ['ppm', 7843.040885569138, 45228.959114430865, 6.766763143827, -45228.959114430865], ['bwt-mtf', 7236.36542113873, 45835.63457886127, 7.334068542886, -45835.63457886127], ['lz78', 9533.0, 43539.0, 5.567187663904, -43539.0]], [1063.0, 1063.0, 1063, 1063, 0.0], [0.0, 0.0, 0, 0, 0.0], [0.0, 0.0, 0, 0, 0.0], [8.0, 8.0, 8, 8, 0.0], [[0, 1, 1063, 1063, 1063, 0, 0, 5571, 1063, 0, 1063, 0, 0, 1063, 0]], [], [], [], [[0, 1, 1.0]], [[8, 1063, 1.0]], [[5571, 1, 1.0]], 0, 0, 8504, 0, 8504], [[['line-76', 1063, 207, 52816, 49.685794920038, 44312, 8504, -0.24082784572, 0.995176364185, True, 1063, 1063, 0, 0, 0], ['line-72', 1063, 207, 52896, 49.761053621825, 44392, 8504, -0.165569143932, 0.996683750377, True, 1063, 1063, 0, 0, 0], ['no-wrapping', 1063, 207, 51488, 48.436500470367, 42984, 8504, -1.49012229539, 0.970153753392, True, 1063, 1063, 0, 0, 0], ['escape-boundary-60', 1063, 207, 53184, 50.03198494826, 44680, 8504, 0.105362182502, 1.002110340669, True, 1063, 1063, 0, 0, 0], ['minimal-quaternary', 1063, 207, 50008, 47.0442144873, 41504, 8504, -2.882408278457, 0.942267108833, True, 1063, 1063, 0, 0, 0], ['ternary-escape', 1063, 207, 70608, 66.423330197554, 62104, 8504, 16.496707431797, 1.330419053361, True, 1063, 1063, 0, 0, 0], ['decimal-escape', 1063, 207, 44312, 41.685794920038, 35808, 8504, -8.24082784572, 0.834941211938, True, 1063, 1063, 0, 0, 0], ['decimal-entity', 1063, 207, 53072, 49.926622765757, 44568, 8504, 0.0, 1.0, True, 1063, 1063, 0, 0, 0], ['binary-escape', 1063, 207, 88160, 82.935089369708, 79656, 8504, 33.008466603951, 1.661139583961, True, 1063, 1063, 0, 0, 0], ['hex-escape', 1063, 207, 35536, 33.42991533396, 27032, 8504, -16.496707431797, 0.669580946639, True, 1063, 1063, 0, 0, 0], ['octal-escape', 1063, 207, 35536, 33.42991533396, 27032, 8504, -16.496707431797, 0.669580946639, True, 1063, 1063, 0, 0, 0], ['shell-escape', 1063, 207, 79384, 74.679209783631, 70880, 8504, 24.752587017874, 1.495779318661, True, 1063, 1063, 0, 0, 0], ['regex-escape', 1063, 207, 61848, 58.182502351834, 53344, 8504, 8.255879586077, 1.1653602653, True, 1063, 1063, 0, 0, 0], ['js-escape', 1063, 207, 61848, 58.182502351834, 53344, 8504, 8.255879586077, 1.1653602653, True, 1063, 1063, 0, 0, 0], ['css-escape', 1063, 207, 61848, 58.182502351834, 53344, 8504, 8.255879586077, 1.1653602653, True, 1063, 1063, 0, 0, 0], ['html-entity', 1063, 207, 61848, 58.182502351834, 53344, 8504, 8.255879586077, 1.1653602653, True, 1063, 1063, 0, 0, 0], ['chr-printable-literal', 1063, 207, 33280, 31.307619943556, 24776, 8504, -18.619002822201, 0.627072656014, True, 1063, 1063, 0, 0, 0], ['double-sha256-checksum', 1063, 207, 53280, 50.122295390405, 44776, 8504, 0.195672624647, 1.0039192041, True, 1063, 1063, 0, 0, 0], ['lf-line-endings', 1063, 207, 52256, 49.158984007526, 43752, 8504, -0.767638758231, 0.984624660838, True, 1063, 1063, 0, 0, 0], ['longer-label', 1063, 207, 53152, 50.001881467545, 44648, 8504, 0.075258701787, 1.001507386192, True, 1063, 1063, 0, 0, 0], ['no-header-footer', 1063, 207, 52624, 49.505174035748, 44120, 8504, -0.421448730009, 0.991558637323, True, 1063, 1063, 0, 0, 0], ['header-footer-excluded', 1063, 207, 52624, 49.505174035748, 44120, 8504, -0.421448730009, 0.991558637323, True, 1063, 1063, 0, 0, 0], ['crlfs-excluded', 1063, 207, 51440, 48.391345249294, 42936, 8504, -1.535277516463, 0.969249321676, True, 1063, 1063, 0, 0, 0], ['container-excluded', 1063, 207, 8504, 8.0, 0, 8504, -41.926622765757, 0.160235152246, True, 1063, 1063, 0, 0, 0], ['data-8bit-symbols', 1063, 207, 53072, 49.926622765757, 44568, 8504, 0.0, 1.0, True, 1063, 1063, 0, 0, 0], ['data-utf8-newline', 1063, 207, 424080, 398.946378174976, 355616, 68464, 349.019755409219, 7.990654205607, True, 1063, 1063, 0, 0, 0], ['data-dict-plus-stream', 1063, 207, 145152, 136.549388523048, 121768, 23384, 86.622765757291, 2.735001507386, True, 1063, 1063, 0, 0, 0], ['reversed', 1063, 207, 53072, 49.926622765757, 44568, 8504, 0.0, 1.0, True, 1063, 1063, 0, 0, 0], ['hapax-merged', 1063, 170, 53072, 49.926622765757, 44568, 8504, 0.0, 1.0, True, 1063, 1063, 0, 0, 0], ['hapax-removed', 1025, 169, 51200, 49.951219512195, 43000, 8200, 0.024596746438, 1.000492657926, True, 1025, 1025, 0, 0, 0], ['dis-merged', 1063, 170, 53072, 49.926622765757, 44568, 8504, 0.0, 1.0, True, 1063, 1063, 0, 0, 0], ['cap-2-overflow', 1063, 208, 53072, 49.926622765757, 44568, 8504, 0.0, 1.0, True, 1063, 1063, 0, 0, 0], ['cap-3-overflow', 1063, 208, 53072, 49.926622765757, 44568, 8504, 0.0, 1.0, True, 1063, 1063, 0, 0, 0], ['cap-5-overflow', 1063, 208, 53072, 49.926622765757, 44568, 8504, 0.0, 1.0, True, 1063, 1063, 0, 0, 0], ['first-half', 531, 141, 26736, 50.350282485876, 22488, 4248, 0.423659720118, 1.008485647469, True, 531, 531, 0, 0, 0], ['second-half', 532, 138, 26784, 50.345864661654, 22528, 4256, 0.419241895897, 1.008397161127, True, 532, 532, 0, 0, 0], ['even-positions', 532, 168, 26784, 50.345864661654, 22528, 4256, 0.419241895897, 1.008397161127, True, 532, 532, 0, 0, 0], ['odd-positions', 531, 170, 26736, 50.350282485876, 22488, 4248, 0.423659720118, 1.008485647469, True, 531, 531, 0, 0, 0]], [['N-half', 99.853245531515, 49.926622765757, 2.0], ['N-double', 24.963311382879, -24.963311382879, 0.5], ['V=V1-literal-width', 50946.0, -2126.0, 0.959941211938], ['V=V-V1-literal-width', 53072.0, 0.0, 1.0]]], [['drop-one-hapax-type', 1062, 206, 53024, 49.928436911488, 44528, 8496, 0.00181414573, 1.00003633624, True, 1062, 1062, 0, 0, 0], ['duplicate-hapax-occurrences', 1101, 207, 54960, 49.91825613079, 46152, 8808, -0.008366634967, 0.999832421372, True, 1101, 1101, 0, 0, 0]], [49.926622765757, 66.423330197554, 41.685794920038, 82.935089369708, 33.42991533396, 33.42991533396, 74.679209783631, 58.182502351834, 58.182502351834, 58.182502351834, 58.182502351834, 49.926622765757, 22.44967074318, 12.666039510818, 20.041392285983, 17.655691439323, 10.581373471308, 10.74694261524, 12.801505174036, 11.514581373471, 11.687676387582, 10.739416745061, 16.933207902164, 13.651928504233, 11.454374412041, 8.767638758231, 11.288805268109, 11.288805268109, 11.64252116651, 8.18062088429, 8.24082784572, 8.210724365005, 8.571966133584, 8.677328316087, 8.233301975541, 8.293508936971, 8.857949200376, 8.602069614299, 8.383819379116, 8.519285042333, 11.559736594544, 77.064910630292, 8.767638758231, 8.173095014111, 7.315145813735, 7.40545625588, 8.428974600188, 7.771401693321, 7.500470366886, 8.233301975541, 8.218250235183, 8.218250235183, 7.789275634995, 9.306679209784, 7.872060206961, 7.774223894638, 7.872060206961, 7.962370649106, 10.428033866416, 7.504233301976, 7.712135465663, 7.950141110066, 7.712135465663, 8.514581373471, 9.249294449671, 9.8673565381, 10.355597365945, 7.155221072437, 7.244590780809, 40, 7.143932267168, 7582, 7.157102539981, 947, 11.101743729652, 54, 8.229539040452, 0.914393226717, 7.29684905832, 7.378213438917, 1.876763875823, 6.807493340676, 0.859022556391, 8.96801505174, 5.551885693752, 7.155221072437, 0.027776447521, 7.748824082785, 8, 7.127444624916, 7.129326092461, 7.507298621679, 4.794874577343, 5.043996227744, 4.900398199137, 5.041565929059, 5.013572035612, 4.940368146358, 5.001612524273, 4.803767388499, 5.045503098939, 4.850519506909, 4.977412443707, 4.921947627072, 4.85476844583, 5.041812052295, 5.037263724909, 5.030752186002, 5.059076612332, 5.062833600255, 5.065542034103, 5.06390994048, 4.590472132646, 0.028476645159, 0.00081091932, 0.010148066009, 0.989851933991, 0.032925682032, 225.05, 224.146341463415, 244.964252116651, 243.0056089701, 228.284084482512, 214.674146341463, 235.71305962091, 367.415749656121, 253.233169908953, 235.0, 235.0, 29.560112330753, 6.348976406564, 0.194731890875], [-0.209902850499, 0.149503719114, -0.05766444464, 0.145997539253, 0.105610888001, 0.0, 0.0883569603, -0.197073235945, 0.151677674714, -0.129624186564, 0.053443624079, -0.026575191824, -0.123494263453, 0.146352620024, 0.13979077066, 0.13039660577, 0.171260115172, 0.176680303017, 0.180587747099, 0.178233133723, -0.504793243809, 0.970550055238, 1.020975781221, 0.991909520498, 1.020483854584, 1.014817496811, 1.0, 1.012396723503, 0.972350085295, 1.021280793145, 0.981813371638, 1.007498286818, 0.996271427809, 0.982673416638, 1.020533673389, 1.019613027953, 1.018295000892, 1.024028263169, 1.024788730368, 1.025336955473, 1.025006596768, 0.929176125474, -43.00908099134, -42.649674421728, -42.856842585481, -42.653180601589, -42.69356725284, -42.799178140841, -42.710821180541, -42.996251376786, -42.647500466127, -42.928802327405, -42.745734516763, -42.825753332666, -42.922672404294, -42.652825520818, -42.659387370181, -42.668781535071, -42.627918025669, -42.622497837824, -42.618590393743, -42.620945007119, -43.303971384651, 0.138554169924, 0.145752865724, 0.141603412942, 0.145682639066, 0.144873718915, 0.142758396825, 0.144528133198, 0.138811139329, 0.145796408737, 0.140162102916, 0.14382884023, 0.142226111836, 0.140284881562, 0.145689751119, 0.145558321252, 0.145370161822, 0.146188633153, 0.146297196231, 0.146375459969, 0.146328298489, 0.13264769404, -5.10922435571, 3.639055120731, -1.403604497558, 3.55371154632, 2.570664094936, 0.0, 2.150687961069, -4.796939987023, 3.691971157244, -3.155169401011, 1.300865925119, -0.646864094524, -3.005961553756, 3.562354531963, 3.402633210847, 3.173970779907, 4.16862538798, 4.3005576399, 4.395668346698, 4.338354937273, -12.287122017334, -1046.879752205622, -1038.131472729182, -1043.174132347471, -1038.216816303593, -1039.199863754976, -1041.770527849912, -1039.619839888843, -1046.567467836935, -1038.078556692668, -1044.925697250923, -1040.469661924794, -1042.417391944436, -1044.776489403668, -1038.208173317949, -1038.367894639065, -1038.596557070005, -1037.601902461932, -1037.469970210012, -1037.374859503214, -1037.43217291264, -1054.057649867246, 85.228285058904, 84.324626522319, 105.142537175555, 103.183894029005, 88.462369541416, 74.852431400368, 95.891344679814, 227.594034715025, 113.411454967857, 95.178285058904, 95.178285058904, -110.261602610342, -133.472738534532, -139.626983050221, 1.609549704742, 1.603086770591, 1.751975737244, 1.737967590173, 1.632679763502, 1.535341963385, 1.685811533067, 2.627744551774, 1.811114747202, 1.680711755674, 1.680711755674, 0.211412886355, 0.045407656523, 0.001392715652, -1070067156997950.0, -1070067156997950.9, -1070067156997930.0, -1070067156997932.0, -1070067156997946.8, -1070067156997960.4, -1070067156997939.2, -1070067156997807.6, -1070067156997921.8, -1070067156997940.0, -1070067156997940.0, -1070067156998145.5, -1070067156998168.6, -1070067156998174.8, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0], [0.183574879227, 0.193236714976, 0.816425120773, 0.035747883349, 0.075258701787]])

    def test_spectrum(self):
        self.assertEqual(self.spectrum, [[1, 38, 0.183574879227, 0.035747883349, 0.183574879227, 0.035747883349, 0.050425725983, 0.050425725983, 0.035747883349, 0.035747883349, 49.926622765757, 594.368421052632], [2, 40, 0.193236714976, 0.075258701787, 0.376811594203, 0.111006585136, 0.095600421158, 0.146026147141, 0.075258701787, 0.111006585136, 49.926622765757, 412.25], [3, 27, 0.130434782609, 0.07619943556, 0.507246376812, 0.187206020696, 0.090541598477, 0.236567745617, 0.07619943556, 0.187206020696, 49.926622765757, 321.333333333333], [4, 23, 0.111111111111, 0.086547507056, 0.618357487923, 0.273753527752, 0.097797632074, 0.334365377692, 0.086547507056, 0.273753527752, 49.926622765757, 346.913043478261], [5, 17, 0.082125603865, 0.079962370649, 0.700483091787, 0.353715898401, 0.086744816047, 0.421110193739, 0.079962370649, 0.353715898401, 49.926622765757, 360.117647058824], [6, 8, 0.038647342995, 0.045155221072, 0.739130434783, 0.398871119473, 0.047318879401, 0.468429073139, 0.045155221072, 0.398871119473, 49.926622765757, 301.625], [7, 18, 0.086956521739, 0.118532455315, 0.826086956522, 0.517403574788, 0.120513577256, 0.588942650395, 0.118532455315, 0.517403574788, 49.926622765757, 267.444444444444], [8, 5, 0.024154589372, 0.037629350894, 0.850241545894, 0.555032925682, 0.037241208616, 0.626183859011, 0.037629350894, 0.555032925682, 49.926622765757, 480.4], [9, 7, 0.033816425121, 0.059266227658, 0.884057971014, 0.61429915334, 0.057241940811, 0.683425799822, 0.059266227658, 0.61429915334, 49.926622765757, 196.857142857143], [10, 3, 0.014492753623, 0.02822201317, 0.898550724638, 0.64252116651, 0.026656191692, 0.710081991514, 0.02822201317, 0.64252116651, 49.926622765757, 475.666666666667], ['>10', 21, 0.101449275362, 0.35747883349, 1.0, 1.0, 0.289918008486, 1.0, 0.35747883349, 1.0, 49.926622765757, 289.619047619048]])

    def test_eligible_anchors(self):
        self.assertEqual(self.per_id, [['DEFAULT_BURST_ROWS', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 149.779868297272, 0.002822201317, 7.125925218149, -0.001519406767, 0.99978682307, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.119570541639, -0.007874083276, 0.998895244552, 49.932075471698, 0.005452705941, 1.000109214396, 52928], ['DEFAULT_CLOSURE_FAIL_MM', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 149.779868297272, 0.002822201317, 7.125925218149, -0.001519406767, 0.99978682307, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.119570541639, -0.007874083276, 0.998895244552, 49.932075471698, 0.005452705941, 1.000109214396, 52928], ['DEFAULT_CLOSURE_WARN_MM', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 149.779868297272, 0.002822201317, 7.125925218149, -0.001519406767, 0.99978682307, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.119570541639, -0.007874083276, 0.998895244552, 49.932075471698, 0.005452705941, 1.000109214396, 52928], ['DEFAULT_MAX_SATURATION_PCT', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 149.779868297272, 0.002822201317, 7.125925218149, -0.001519406767, 0.99978682307, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.119570541639, -0.007874083276, 0.998895244552, 49.932075471698, 0.005452705941, 1.000109214396, 52928], ['DEFAULT_STALE_GAP_FACTOR', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 149.779868297272, 0.002822201317, 7.125925218149, -0.001519406767, 0.99978682307, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.119570541639, -0.007874083276, 0.998895244552, 49.932075471698, 0.005452705941, 1.000109214396, 52928], ['DEFAULT_TORQUE_CAP', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 149.779868297272, 0.002822201317, 7.125925218149, -0.001519406767, 0.99978682307, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.119570541639, -0.007874083276, 0.998895244552, 49.932075471698, 0.005452705941, 1.000109214396, 52928], ['DataError', 16, 0.015051740357, 6.053925881531, 0.06316104092, 0.012784683054, 16, 0, 798.825964252117, 0.015051740357, 7.128412745045, 0.000968120129, 1.000135829905, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.121969723319, -0.005474901597, 0.999231856312, 49.940783190067, 0.01416042431, 1.000283624718, 52288], ['Optional', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 9, 0, 449.339604891816, 0.008466603951, 7.127596063263, 0.000151438347, 1.000021247215, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117256636676, -0.01018798824, 0.998570597349, 49.92789373814, 0.001270972383, 1.000025456807, 52624], ['Path', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 9, 0, 449.339604891816, 0.008466603951, 7.127596063263, 0.000151438347, 1.000021247215, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117256636676, -0.01018798824, 0.998570597349, 49.92789373814, 0.001270972383, 1.000025456807, 52624], ['SeedTriage', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 9, 0, 449.339604891816, 0.008466603951, 7.127596063263, 0.000151438347, 1.000021247215, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117256636676, -0.01018798824, 0.998570597349, 49.92789373814, 0.001270972383, 1.000025456807, 52624], ['Sequence', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 6, 0, 299.559736594544, 0.005644402634, 7.127003605181, -0.000441019735, 0.999938123723, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117339793097, -0.010104831819, 0.998582264423, 49.937559129612, 0.010936363855, 1.000219048741, 52784], ['TORQUE_COLUMNS', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 149.779868297272, 0.002822201317, 7.125925218149, -0.001519406767, 0.99978682307, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.119570541639, -0.007874083276, 0.998895244552, 49.932075471698, 0.005452705941, 1.000109214396, 52928], ['Thresholds', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 0, 349.486359360301, 0.006585136406, 7.127231076857, -0.000213548059, 0.999970038623, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117123199541, -0.010321425375, 0.998551875754, 49.924242424242, -0.002380341515, 0.999952323202, 52720], ['_parse_finite', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 199.706491063029, 0.003762935089, 7.126386823606, -0.00105780131, 0.999851587579, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.118506160317, -0.008938464599, 0.998745908938, 49.933899905571, 0.007277139814, 1.000145756701, 52880], ['_runs', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 149.779868297272, 0.002822201317, 7.125925218149, -0.001519406767, 0.99978682307, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.119570541639, -0.007874083276, 0.998895244552, 49.932075471698, 0.005452705941, 1.000109214396, 52928], ['_write_fixture', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 249.633113828786, 0.004703668862, 7.126730070289, -0.000714554627, 0.999899746029, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117785598969, -0.009659025947, 0.998644812208, 49.93572778828, 0.009105022522, 1.000182368084, 52832], ['add_argument', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 10, 0, 499.266227657573, 0.009407337723, 7.127747316486, 0.00030269157, 1.000042468456, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117563894973, -0.009880729943, 0.99861370653, 49.929724596391, 0.003101830634, 1.000062127788, 52576], ['anomalies', 22, 0.020696142992, 5.594494262894, 0.080255667309, 0.016244875874, 22, 0, 1098.385700846661, 0.020696142992, 7.128857367141, 0.001412742225, 1.000198211603, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.129669742183, 0.002225117267, 1.000312190046, 49.936599423631, 0.009976657874, 1.000199826412, 51984], ['append', 15, 0.014111006585, 6.147035285923, 0.060124179359, 0.01216997956, 15, 0, 748.89934148636, 0.014111006585, 7.12832211318, 0.000877488264, 1.000123114007, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.120974321339, -0.006470303577, 0.999092198689, 49.93893129771, 0.012308531953, 1.000246532436, 52336], ['args', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 12, 0, 599.119473189088, 0.011288805268, 7.128007058734, 0.000562433818, 1.000078911005, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.118584036956, -0.00886058796, 0.998756835244, 49.933396764986, 0.006773999228, 1.0001356791, 52480], ['bad', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 149.779868297272, 0.002822201317, 7.125925218149, -0.001519406767, 0.99978682307, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.119570541639, -0.007874083276, 0.998895244552, 49.932075471698, 0.005452705941, 1.000109214396, 52928], ['beside_script', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 149.779868297272, 0.002822201317, 7.125925218149, -0.001519406767, 0.99978682307, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.119570541639, -0.007874083276, 0.998895244552, 49.932075471698, 0.005452705941, 1.000109214396, 52928], ['bool', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 249.633113828786, 0.004703668862, 7.126730070289, -0.000714554627, 0.999899746029, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117785598969, -0.009659025947, 0.998644812208, 49.93572778828, 0.009105022522, 1.000182368084, 52832], ['breach', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 8, 0, 399.412982126058, 0.007525870179, 7.127425809527, -1.8815389e-05, 0.999997360149, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117103515081, -0.010341109835, 0.99854911397, 49.926066350711, -0.000556415046, 0.999988855344, 52672], ['burst', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 249.633113828786, 0.004703668862, 7.126730070289, -0.000714554627, 0.999899746029, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117785598969, -0.009659025947, 0.998644812208, 49.93572778828, 0.009105022522, 1.000182368084, 52832], ['burst_rows', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 0, 349.486359360301, 0.006585136406, 7.127231076857, -0.000213548059, 0.999970038623, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117123199541, -0.010321425375, 0.998551875754, 49.924242424242, -0.002380341515, 0.999952323202, 52720], ['c', 13, 0.01222953904, 6.35348616339, 0.053857679465, 0.010901551842, 13, 0, 649.046095954845, 0.01222953904, 7.12812039595, 0.000675771034, 1.000094812527, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.119274698795, -0.008169926121, 0.998853736991, 49.935238095238, 0.008615329481, 1.000172559829, 52432], ['check', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 14, 0, 698.972718720602, 0.013170272813, 7.128224996935, 0.000780372019, 1.000109488331, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.120073884529, -0.007370740387, 0.998965864938, 49.93708293613, 0.010460170372, 1.000209510874, 52384], ['checks', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 6, 0, 299.559736594544, 0.005644402634, 7.127003605181, -0.000441019735, 0.999938123723, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117339793097, -0.010104831819, 0.998582264423, 49.937559129612, 0.010936363855, 1.000219048741, 52784], ['clean', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 149.779868297272, 0.002822201317, 7.125925218149, -0.001519406767, 0.99978682307, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.119570541639, -0.007874083276, 0.998895244552, 49.932075471698, 0.005452705941, 1.000109214396, 52928], ['closure', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 14, 0, 698.972718720602, 0.013170272813, 7.128224996935, 0.000780372019, 1.000109488331, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.120073884529, -0.007370740387, 0.998965864938, 49.93708293613, 0.010460170372, 1.000209510874, 52384], ['closure_breach_episodes', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 199.706491063029, 0.003762935089, 7.126386823606, -0.00105780131, 0.999851587579, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.118506160317, -0.008938464599, 0.998745908938, 49.933899905571, 0.007277139814, 1.000145756701, 52880], ['closure_breach_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 249.633113828786, 0.004703668862, 7.126730070289, -0.000714554627, 0.999899746029, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117785598969, -0.009659025947, 0.998644812208, 49.93572778828, 0.009105022522, 1.000182368084, 52832], ['closure_fail_mm', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 0, 349.486359360301, 0.006585136406, 7.127231076857, -0.000213548059, 0.999970038623, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117123199541, -0.010321425375, 0.998551875754, 49.924242424242, -0.002380341515, 0.999952323202, 52720], ['closure_max_mm', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 149.779868297272, 0.002822201317, 7.125925218149, -0.001519406767, 0.99978682307, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.119570541639, -0.007874083276, 0.998895244552, 49.932075471698, 0.005452705941, 1.000109214396, 52928], ['closure_warn_mm', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 0, 349.486359360301, 0.006585136406, 7.127231076857, -0.000213548059, 0.999970038623, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117123199541, -0.010321425375, 0.998551875754, 49.924242424242, -0.002380341515, 0.999952323202, 52720], ['closure_warn_rows', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 199.706491063029, 0.003762935089, 7.126386823606, -0.00105780131, 0.999851587579, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.118506160317, -0.008938464599, 0.998745908938, 49.933899905571, 0.007277139814, 1.000145756701, 52880], ['column', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 149.779868297272, 0.002822201317, 7.125925218149, -0.001519406767, 0.99978682307, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.119570541639, -0.007874083276, 0.998895244552, 49.932075471698, 0.005452705941, 1.000109214396, 52928], ['cubes', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 0, 349.486359360301, 0.006585136406, 7.127231076857, -0.000213548059, 0.999970038623, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117123199541, -0.010321425375, 0.998551875754, 49.924242424242, -0.002380341515, 0.999952323202, 52720], ['current', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 0, 349.486359360301, 0.006585136406, 7.127231076857, -0.000213548059, 0.999970038623, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117123199541, -0.010321425375, 0.998551875754, 49.924242424242, -0.002380341515, 0.999952323202, 52720], ['d', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 0, 349.486359360301, 0.006585136406, 7.127231076857, -0.000213548059, 0.999970038623, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117123199541, -0.010321425375, 0.998551875754, 49.924242424242, -0.002380341515, 0.999952323202, 52720], ['default', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 8, 0, 399.412982126058, 0.007525870179, 7.127425809527, -1.8815389e-05, 0.999997360149, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117103515081, -0.010341109835, 0.99854911397, 49.926066350711, -0.000556415046, 0.999988855344, 52672], ['deltas', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 199.706491063029, 0.003762935089, 7.126386823606, -0.00105780131, 0.999851587579, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.118506160317, -0.008938464599, 0.998745908938, 49.933899905571, 0.007277139814, 1.000145756701, 52880], ['detail', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 199.706491063029, 0.003762935089, 7.126386823606, -0.00105780131, 0.999851587579, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.118506160317, -0.008938464599, 0.998745908938, 49.933899905571, 0.007277139814, 1.000145756701, 52880], ['dict', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 199.706491063029, 0.003762935089, 7.126386823606, -0.00105780131, 0.999851587579, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.118506160317, -0.008938464599, 0.998745908938, 49.933899905571, 0.007277139814, 1.000145756701, 52880], ['directory', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 14, 0, 698.972718720602, 0.013170272813, 7.128224996935, 0.000780372019, 1.000109488331, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.120073884529, -0.007370740387, 0.998965864938, 49.93708293613, 0.010460170372, 1.000209510874, 52384], ['encoding', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 199.706491063029, 0.003762935089, 7.126386823606, -0.00105780131, 0.999851587579, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.118506160317, -0.008938464599, 0.998745908938, 49.933899905571, 0.007277139814, 1.000145756701, 52880], ['entry', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 0, 349.486359360301, 0.006585136406, 7.127231076857, -0.000213548059, 0.999970038623, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117123199541, -0.010321425375, 0.998551875754, 49.924242424242, -0.002380341515, 0.999952323202, 52720], ['events', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 149.779868297272, 0.002822201317, 7.125925218149, -0.001519406767, 0.99978682307, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.119570541639, -0.007874083276, 0.998895244552, 49.932075471698, 0.005452705941, 1.000109214396, 52928], ['exc', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 149.779868297272, 0.002822201317, 7.125925218149, -0.001519406767, 0.99978682307, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.119570541639, -0.007874083276, 0.998895244552, 49.932075471698, 0.005452705941, 1.000109214396, 52928], ['failed', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 149.779868297272, 0.002822201317, 7.125925218149, -0.001519406767, 0.99978682307, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.119570541639, -0.007874083276, 0.998895244552, 49.932075471698, 0.005452705941, 1.000109214396, 52928], ['fieldnames', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 199.706491063029, 0.003762935089, 7.126386823606, -0.00105780131, 0.999851587579, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.118506160317, -0.008938464599, 0.998745908938, 49.933899905571, 0.007277139814, 1.000145756701, 52880], ['final', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 149.779868297272, 0.002822201317, 7.125925218149, -0.001519406767, 0.99978682307, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.119570541639, -0.007874083276, 0.998895244552, 49.932075471698, 0.005452705941, 1.000109214396, 52928], ['final_outside_box', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 199.706491063029, 0.003762935089, 7.126386823606, -0.00105780131, 0.999851587579, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.118506160317, -0.008938464599, 0.998745908938, 49.933899905571, 0.007277139814, 1.000145756701, 52880], ['float', 20, 0.018814675447, 5.731997786644, 0.074752927654, 0.015131043971, 20, 0, 998.532455315146, 0.018814675447, 7.128724701803, 0.001280076887, 1.000179598293, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.126800514539, -0.000644110377, 0.99990962955, 49.93288590604, 0.006263140283, 1.000125446905, 52080], ['frozen', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 8, 0, 399.412982126058, 0.007525870179, 7.127425809527, -1.8815389e-05, 0.999997360149, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117103515081, -0.010341109835, 0.99854911397, 49.926066350711, -0.000556415046, 0.999988855344, 52672], ['frozen_rows', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 149.779868297272, 0.002822201317, 7.125925218149, -0.001519406767, 0.99978682307, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.119570541639, -0.007874083276, 0.998895244552, 49.932075471698, 0.005452705941, 1.000109214396, 52928], ['get', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 10, 0, 499.266227657573, 0.009407337723, 7.127747316486, 0.00030269157, 1.000042468456, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117563894973, -0.009880729943, 0.99861370653, 49.929724596391, 0.003101830634, 1.000062127788, 52576], ['help', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 199.706491063029, 0.003762935089, 7.126386823606, -0.00105780131, 0.999851587579, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.118506160317, -0.008938464599, 0.998745908938, 49.933899905571, 0.007277139814, 1.000145756701, 52880], ['i', 13, 0.01222953904, 6.35348616339, 0.053857679465, 0.010901551842, 13, 0, 649.046095954845, 0.01222953904, 7.12812039595, 0.000675771034, 1.000094812527, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.119274698795, -0.008169926121, 0.998853736991, 49.935238095238, 0.008615329481, 1.000172559829, 52432], ['int', 29, 0.027281279398, 5.195944886404, 0.098255015901, 0.019888197193, 29, 0, 1447.872060206961, 0.027281279398, 7.129240306227, 0.001795681311, 1.000251939006, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.141710869809, 0.014266244893, 1.002001593228, 49.934235976789, 0.007613211032, 1.000152488004, 51632], ['isinstance', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 249.633113828786, 0.004703668862, 7.126730070289, -0.000714554627, 0.999899746029, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117785598969, -0.009659025947, 0.998644812208, 49.93572778828, 0.009105022522, 1.000182368084, 52832], ['isolated', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 249.633113828786, 0.004703668862, 7.126730070289, -0.000714554627, 0.999899746029, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117785598969, -0.009659025947, 0.998644812208, 49.93572778828, 0.009105022522, 1.000182368084, 52832], ['join', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 6, 0, 299.559736594544, 0.005644402634, 7.127003605181, -0.000441019735, 0.999938123723, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117339793097, -0.010104831819, 0.998582264423, 49.937559129612, 0.010936363855, 1.000219048741, 52784], ['json', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 249.633113828786, 0.004703668862, 7.126730070289, -0.000714554627, 0.999899746029, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117785598969, -0.009659025947, 0.998644812208, 49.93572778828, 0.009105022522, 1.000182368084, 52832], ['key', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 199.706491063029, 0.003762935089, 7.126386823606, -0.00105780131, 0.999851587579, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.118506160317, -0.008938464599, 0.998745908938, 49.933899905571, 0.007277139814, 1.000145756701, 52880], ['len', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 9, 0, 449.339604891816, 0.008466603951, 7.127596063263, 0.000151438347, 1.000021247215, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117256636676, -0.01018798824, 0.998570597349, 49.92789373814, 0.001270972383, 1.000025456807, 52624], ['lengths', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 199.706491063029, 0.003762935089, 7.126386823606, -0.00105780131, 0.999851587579, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.118506160317, -0.008938464599, 0.998745908938, 49.933899905571, 0.007277139814, 1.000145756701, 52880], ['lines', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 8, 0, 399.412982126058, 0.007525870179, 7.127425809527, -1.8815389e-05, 0.999997360149, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117103515081, -0.010341109835, 0.99854911397, 49.926066350711, -0.000556415046, 0.999988855344, 52672], ['list', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 12, 0, 599.119473189088, 0.011288805268, 7.128007058734, 0.000562433818, 1.000078911005, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.118584036956, -0.00886058796, 0.998756835244, 49.933396764986, 0.006773999228, 1.0001356791, 52480], ['main', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 0, 349.486359360301, 0.006585136406, 7.127231076857, -0.000213548059, 0.999970038623, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117123199541, -0.010321425375, 0.998551875754, 49.924242424242, -0.002380341515, 0.999952323202, 52720], ['max', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 249.633113828786, 0.004703668862, 7.126730070289, -0.000714554627, 0.999899746029, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117785598969, -0.009659025947, 0.998644812208, 49.93572778828, 0.009105022522, 1.000182368084, 52832], ['max_saturation_pct', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 6, 0, 299.559736594544, 0.005644402634, 7.127003605181, -0.000441019735, 0.999938123723, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117339793097, -0.010104831819, 0.998582264423, 49.937559129612, 0.010936363855, 1.000219048741, 52784], ['missed', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 0, 349.486359360301, 0.006585136406, 7.127231076857, -0.000213548059, 0.999970038623, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117123199541, -0.010321425375, 0.998551875754, 49.924242424242, -0.002380341515, 0.999952323202, 52720], ['missed_pick', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 0, 349.486359360301, 0.006585136406, 7.127231076857, -0.000213548059, 0.999970038623, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117123199541, -0.010321425375, 0.998551875754, 49.924242424242, -0.002380341515, 0.999952323202, 52720], ['missing', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 149.779868297272, 0.002822201317, 7.125925218149, -0.001519406767, 0.99978682307, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.119570541639, -0.007874083276, 0.998895244552, 49.932075471698, 0.005452705941, 1.000109214396, 52928], ['missing_events', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 149.779868297272, 0.002822201317, 7.125925218149, -0.001519406767, 0.99978682307, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.119570541639, -0.007874083276, 0.998895244552, 49.932075471698, 0.005452705941, 1.000109214396, 52928], ['name', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 6, 0, 299.559736594544, 0.005644402634, 7.127003605181, -0.000441019735, 0.999938123723, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117339793097, -0.010104831819, 0.998582264423, 49.937559129612, 0.010936363855, 1.000219048741, 52784], ['ok', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 249.633113828786, 0.004703668862, 7.126730070289, -0.000714554627, 0.999899746029, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117785598969, -0.009659025947, 0.998644812208, 49.93572778828, 0.009105022522, 1.000182368084, 52832], ['outcome', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 9, 0, 449.339604891816, 0.008466603951, 7.127596063263, 0.000151438347, 1.000021247215, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117256636676, -0.01018798824, 0.998570597349, 49.92789373814, 0.001270972383, 1.000025456807, 52624], ['parser', 12, 0.011288805268, 6.46896338081, 0.050618367585, 0.010245869556, 12, 0, 599.119473189088, 0.011288805268, 7.128007058734, 0.000562433818, 1.000078911005, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.118584036956, -0.00886058796, 0.998756835244, 49.933396764986, 0.006773999228, 1.0001356791, 52480], ['part', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 149.779868297272, 0.002822201317, 7.125925218149, -0.001519406767, 0.99978682307, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.119570541639, -0.007874083276, 0.998895244552, 49.932075471698, 0.005452705941, 1.000109214396, 52928], ['path', 19, 0.017873941675, 5.805998368088, 0.071932094623, 0.01456006769, 19, 0, 948.605832549389, 0.017873941675, 7.12865317034, 0.001208545425, 1.000169562233, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.125474049226, -0.001970575689, 0.999723522834, 49.931034482759, 0.004411717001, 1.000088364018, 52128], ['payload', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 149.779868297272, 0.002822201317, 7.125925218149, -0.001519406767, 0.99978682307, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.119570541639, -0.007874083276, 0.998895244552, 49.932075471698, 0.005452705941, 1.000109214396, 52928], ['pose', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 249.633113828786, 0.004703668862, 7.126730070289, -0.000714554627, 0.999899746029, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117785598969, -0.009659025947, 0.998644812208, 49.93572778828, 0.009105022522, 1.000182368084, 52832], ['positive', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 149.779868297272, 0.002822201317, 7.125925218149, -0.001519406767, 0.99978682307, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.119570541639, -0.007874083276, 0.998895244552, 49.932075471698, 0.005452705941, 1.000109214396, 52928], ['previous', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 199.706491063029, 0.003762935089, 7.126386823606, -0.00105780131, 0.999851587579, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.118506160317, -0.008938464599, 0.998745908938, 49.933899905571, 0.007277139814, 1.000145756701, 52880], ['print', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 249.633113828786, 0.004703668862, 7.126730070289, -0.000714554627, 0.999899746029, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117785598969, -0.009659025947, 0.998644812208, 49.93572778828, 0.009105022522, 1.000182368084, 52832], ['r', 35, 0.032925682032, 4.924642864586, 0.1123918919, 0.022749699733, 35, 0, 1747.431796801504, 0.032925682032, 7.129499871151, 0.002055246235, 1.000288356675, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.154141406987, 0.026696782071, 1.003745631636, 49.945525291829, 0.018902526071, 1.000378606143, 51344], ['range', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 249.633113828786, 0.004703668862, 7.126730070289, -0.000714554627, 0.999899746029, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117785598969, -0.009659025947, 0.998644812208, 49.93572778828, 0.009105022522, 1.000182368084, 52832], ['raw', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 0, 349.486359360301, 0.006585136406, 7.127231076857, -0.000213548059, 0.999970038623, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117123199541, -0.010321425375, 0.998551875754, 49.924242424242, -0.002380341515, 0.999952323202, 52720], ['reader', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 149.779868297272, 0.002822201317, 7.125925218149, -0.001519406767, 0.99978682307, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.119570541639, -0.007874083276, 0.998895244552, 49.932075471698, 0.005452705941, 1.000109214396, 52928], ['result', 11, 0.010348071496, 6.594494262894, 0.047300570236, 0.009574300707, 11, 0, 549.19285042333, 0.010348071496, 7.127883390799, 0.000438765883, 1.000061560055, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.118010407565, -0.009434217351, 0.998676353469, 49.931558935361, 0.004936169604, 1.000098868486, 52528], ['results', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 0, 349.486359360301, 0.006585136406, 7.127231076857, -0.000213548059, 0.999970038623, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117123199541, -0.010321425375, 0.998551875754, 49.924242424242, -0.002380341515, 0.999952323202, 52720], ['results_dir', 8, 0.007525870179, 7.053925881531, 0.036797056156, 0.007448241723, 8, 0, 399.412982126058, 0.007525870179, 7.127425809527, -1.8815389e-05, 0.999997360149, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117103515081, -0.010341109835, 0.99854911397, 49.926066350711, -0.000556415046, 0.999988855344, 52672], ['row', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 0, 349.486359360301, 0.006585136406, 7.127231076857, -0.000213548059, 0.999970038623, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117123199541, -0.010321425375, 0.998551875754, 49.924242424242, -0.002380341515, 0.999952323202, 52720], ['row_number', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 0, 349.486359360301, 0.006585136406, 7.127231076857, -0.000213548059, 0.999970038623, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117123199541, -0.010321425375, 0.998551875754, 49.924242424242, -0.002380341515, 0.999952323202, 52720], ['rows', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 9, 0, 449.339604891816, 0.008466603951, 7.127596063263, 0.000151438347, 1.000021247215, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117256636676, -0.01018798824, 0.998570597349, 49.92789373814, 0.001270972383, 1.000025456807, 52624], ['saturated', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 199.706491063029, 0.003762935089, 7.126386823606, -0.00105780131, 0.999851587579, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.118506160317, -0.008938464599, 0.998745908938, 49.933899905571, 0.007277139814, 1.000145756701, 52880], ['saturated_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 249.633113828786, 0.004703668862, 7.126730070289, -0.000714554627, 0.999899746029, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117785598969, -0.009659025947, 0.998644812208, 49.93572778828, 0.009105022522, 1.000182368084, 52832], ['saturation_bursts', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 249.633113828786, 0.004703668862, 7.126730070289, -0.000714554627, 0.999899746029, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117785598969, -0.009659025947, 0.998644812208, 49.93572778828, 0.009105022522, 1.000182368084, 52832], ['saturation_max_run', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 249.633113828786, 0.004703668862, 7.126730070289, -0.000714554627, 0.999899746029, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117785598969, -0.009659025947, 0.998644812208, 49.93572778828, 0.009105022522, 1.000182368084, 52832], ['saturation_pct', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 199.706491063029, 0.003762935089, 7.126386823606, -0.00105780131, 0.999851587579, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.118506160317, -0.008938464599, 0.998745908938, 49.933899905571, 0.007277139814, 1.000145756701, 52880], ['saturation_runs', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 199.706491063029, 0.003762935089, 7.126386823606, -0.00105780131, 0.999851587579, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.118506160317, -0.008938464599, 0.998745908938, 49.933899905571, 0.007277139814, 1.000145756701, 52880], ['seed', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 14, 0, 698.972718720602, 0.013170272813, 7.128224996935, 0.000780372019, 1.000109488331, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.120073884529, -0.007370740387, 0.998965864938, 49.93708293613, 0.010460170372, 1.000209510874, 52384], ['seeds', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 199.706491063029, 0.003762935089, 7.126386823606, -0.00105780131, 0.999851587579, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.118506160317, -0.008938464599, 0.998745908938, 49.933899905571, 0.007277139814, 1.000145756701, 52880], ['self', 14, 0.013170272813, 6.246570959473, 0.057024555675, 0.011542572129, 14, 0, 698.972718720602, 0.013170272813, 7.128224996935, 0.000780372019, 1.000109488331, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.120073884529, -0.007370740387, 0.998965864938, 49.93708293613, 0.010460170372, 1.000209510874, 52384], ['self_test', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 149.779868297272, 0.002822201317, 7.125925218149, -0.001519406767, 0.99978682307, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.119570541639, -0.007874083276, 0.998895244552, 49.932075471698, 0.005452705941, 1.000109214396, 52928], ['stale', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 199.706491063029, 0.003762935089, 7.126386823606, -0.00105780131, 0.999851587579, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.118506160317, -0.008938464599, 0.998745908938, 49.933899905571, 0.007277139814, 1.000145756701, 52880], ['stale_frozen_rows', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 249.633113828786, 0.004703668862, 7.126730070289, -0.000714554627, 0.999899746029, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117785598969, -0.009659025947, 0.998644812208, 49.93572778828, 0.009105022522, 1.000182368084, 52832], ['stale_gap_factor', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 6, 0, 299.559736594544, 0.005644402634, 7.127003605181, -0.000441019735, 0.999938123723, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117339793097, -0.010104831819, 0.998582264423, 49.937559129612, 0.010936363855, 1.000219048741, 52784], ['stale_gaps', 5, 0.004703668862, 7.731997786644, 0.025208901533, 0.005102636238, 5, 0, 249.633113828786, 0.004703668862, 7.126730070289, -0.000714554627, 0.999899746029, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117785598969, -0.009659025947, 0.998644812208, 49.93572778828, 0.009105022522, 1.000182368084, 52832], ['stale_nonincreasing_t', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 199.706491063029, 0.003762935089, 7.126386823606, -0.00105780131, 0.999851587579, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.118506160317, -0.008938464599, 0.998745908938, 49.933899905571, 0.007277139814, 1.000145756701, 52880], ['stale_rows', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 199.706491063029, 0.003762935089, 7.126386823606, -0.00105780131, 0.999851587579, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.118506160317, -0.008938464599, 0.998745908938, 49.933899905571, 0.007277139814, 1.000145756701, 52880], ['str', 26, 0.024459078081, 5.35348616339, 0.090761617919, 0.018371428046, 26, 0, 1298.09219190969, 0.024459078081, 7.129089192184, 0.001644567268, 1.000230737291, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.136196183528, 0.008751558613, 1.00122786764, 49.944069431051, 0.017446665294, 1.000349446134, 51792], ['sum', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 0, 349.486359360301, 0.006585136406, 7.127231076857, -0.000213548059, 0.999970038623, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117123199541, -0.010321425375, 0.998551875754, 49.924242424242, -0.002380341515, 0.999952323202, 52720], ['taus', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 0, 349.486359360301, 0.006585136406, 7.127231076857, -0.000213548059, 0.999970038623, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117123199541, -0.010321425375, 0.998551875754, 49.924242424242, -0.002380341515, 0.999952323202, 52720], ['thresholds', 24, 0.022577610536, 5.46896338081, 0.085587128083, 0.017324038522, 24, 0, 1198.238946378175, 0.022577610536, 7.128978219586, 0.00153359467, 1.000215167532, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.132808162422, 0.005363537506, 1.000752519001, 49.940327237729, 0.013704471971, 1.000274492269, 51888], ['times', 10, 0.009407337723, 6.731997786644, 0.043897133446, 0.008885397231, 10, 0, 499.266227657573, 0.009407337723, 7.127747316486, 0.00030269157, 1.000042468456, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117563894973, -0.009880729943, 0.99861370653, 49.929724596391, 0.003101830634, 1.000062127788, 52576], ['torque_cap', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 6, 0, 299.559736594544, 0.005644402634, 7.127003605181, -0.000441019735, 0.999938123723, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117339793097, -0.010104831819, 0.998582264423, 49.937559129612, 0.010936363855, 1.000219048741, 52784], ['triage', 31, 0.029162746943, 5.099729571144, 0.103086320216, 0.02086612114, 31, 0, 1547.725305738476, 0.029162746943, 7.129332450024, 0.001887825108, 1.000264867033, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.145656044028, 0.018211419112, 1.002555111975, 49.937984496124, 0.011361730367, 1.000227568574, 51536], ['triage_seed', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 149.779868297272, 0.002822201317, 7.125925218149, -0.001519406767, 0.99978682307, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.119570541639, -0.007874083276, 0.998895244552, 49.932075471698, 0.005452705941, 1.000109214396, 52928], ['tuple', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 199.706491063029, 0.003762935089, 7.126386823606, -0.00105780131, 0.999851587579, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.118506160317, -0.008938464599, 0.998745908938, 49.933899905571, 0.007277139814, 1.000145756701, 52880], ['type', 6, 0.005644402634, 7.46896338081, 0.029221585564, 0.005914859925, 6, 0, 299.559736594544, 0.005644402634, 7.127003605181, -0.000441019735, 0.999938123723, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117339793097, -0.010104831819, 0.998582264423, 49.937559129612, 0.010936363855, 1.000219048741, 52784], ['unsorted', 3, 0.002822201317, 8.46896338081, 0.016566993668, 0.003353392536, 3, 0, 149.779868297272, 0.002822201317, 7.125925218149, -0.001519406767, 0.99978682307, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.119570541639, -0.007874083276, 0.998895244552, 49.932075471698, 0.005452705941, 1.000109214396, 52928], ['v', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 199.706491063029, 0.003762935089, 7.126386823606, -0.00105780131, 0.999851587579, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.118506160317, -0.008938464599, 0.998745908938, 49.933899905571, 0.007277139814, 1.000145756701, 52880], ['value', 7, 0.006585136406, 7.246570959473, 0.033076746571, 0.006695198736, 7, 0, 349.486359360301, 0.006585136406, 7.127231076857, -0.000213548059, 0.999970038623, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117123199541, -0.010321425375, 0.998551875754, 49.924242424242, -0.002380341515, 0.999952323202, 52720], ['verified', 9, 0.008466603951, 6.884000880089, 0.04039946586, 0.008177420116, 9, 0, 449.339604891816, 0.008466603951, 7.127596063263, 0.000151438347, 1.000021247215, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.117256636676, -0.01018798824, 0.998570597349, 49.92789373814, 0.001270972383, 1.000025456807, 52624], ['warn_only', 4, 0.003762935089, 8.053925881531, 0.021006795926, 0.00425207096, 4, 0, 199.706491063029, 0.003762935089, 7.126386823606, -0.00105780131, 0.999851587579, 49.928436911488, 0.00181414573, 1.00003633624, 53024, 7.118506160317, -0.008938464599, 0.998745908938, 49.933899905571, 0.007277139814, 1.000145756701, 52880]])
        self.assertEqual(self.singletons, ['ArgumentParser', 'DictReader', 'Error', 'Exception', 'JSONDecodeError', 'TemporaryDirectory', 'TypeError', '__doc__', '__file__', '__name__', 'abs', 'all', 'argparse', 'asdict', 'default_factory', 'description', 'exit', 'field', 'file', 'indent', 'is_dir', 'loads', 'map', 'median', 'nargs', 'newline', 'object', 'open', 'parse_args', 'property', 'read_text', 'resolve', 'split', 'splitlines', 'statistics', 'stderr', 'tempfile', 'values'])
        self.assertEqual(self.exactly_two, ['FROZEN_COLUMNS', 'OSError', 'REQUIRED_COLUMNS', 'UnicodeDecodeError', 'ValueError', 'a', 'action', 'any', 'argv', 'b', 'cl', 'classify', 'csv', 'dataclass', 'dumps', 'enumerate', 'exists', 'flag', 'flags', 'gap_limit', 'handle', 'index', 'isfinite', 'kwargs', 'math', 'parent', 'parse_seeds', 'render_text', 'sorted_count', 'strip', 'sys', 't', 'tau', 'tmp', 'triage_control_log', 'triage_result_json', 'validate', 'verdict', 'write_text', 'zip'])
        self.assertEqual(self.eligible_ids, ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'DataError', 'Optional', 'Path', 'SeedTriage', 'Sequence', 'TORQUE_COLUMNS', 'Thresholds', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'append', 'args', 'bad', 'beside_script', 'bool', 'breach', 'burst', 'burst_rows', 'c', 'check', 'checks', 'clean', 'closure', 'closure_breach_episodes', 'closure_breach_rows', 'closure_fail_mm', 'closure_max_mm', 'closure_warn_mm', 'closure_warn_rows', 'column', 'cubes', 'current', 'd', 'default', 'deltas', 'detail', 'dict', 'directory', 'encoding', 'entry', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'join', 'json', 'key', 'len', 'lengths', 'lines', 'list', 'main', 'max', 'max_saturation_pct', 'missed', 'missed_pick', 'missing', 'missing_events', 'name', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'r', 'range', 'raw', 'reader', 'result', 'results', 'results_dir', 'row', 'row_number', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seed', 'seeds', 'self', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gap_factor', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'str', 'sum', 'taus', 'thresholds', 'times', 'torque_cap', 'triage', 'triage_seed', 'tuple', 'type', 'unsorted', 'v', 'value', 'verified', 'warn_only'])
        self.assertEqual(self.elig_counts, [38, 40, 129])
        self.assertEqual(self.agg, [129, [0.005739429459, 0.006773999228, -0.002380341515, 0.018902526071], [0.00181414573, 0.00181414573, 0.00181414573, 0.00181414573]])
        self.assertEqual(self.bands, [[], [], ['Thresholds', 'breach', 'burst_rows', 'closure_fail_mm', 'closure_warn_mm', 'cubes', 'current', 'd', 'default', 'entry', 'frozen', 'lines', 'main', 'missed', 'missed_pick', 'raw', 'results', 'results_dir', 'row', 'row_number', 'sum', 'taus', 'value'], ['DEFAULT_BURST_ROWS', 'DEFAULT_CLOSURE_FAIL_MM', 'DEFAULT_CLOSURE_WARN_MM', 'DEFAULT_MAX_SATURATION_PCT', 'DEFAULT_STALE_GAP_FACTOR', 'DEFAULT_TORQUE_CAP', 'Optional', 'Path', 'SeedTriage', 'TORQUE_COLUMNS', '_parse_finite', '_runs', '_write_fixture', 'add_argument', 'anomalies', 'args', 'bad', 'beside_script', 'bool', 'burst', 'c', 'clean', 'closure_breach_episodes', 'closure_breach_rows', 'closure_max_mm', 'closure_warn_rows', 'column', 'deltas', 'detail', 'dict', 'encoding', 'events', 'exc', 'failed', 'fieldnames', 'final', 'final_outside_box', 'float', 'frozen_rows', 'get', 'help', 'i', 'int', 'isinstance', 'isolated', 'json', 'key', 'len', 'lengths', 'list', 'max', 'missing', 'missing_events', 'ok', 'outcome', 'parser', 'part', 'path', 'payload', 'pose', 'positive', 'previous', 'print', 'range', 'reader', 'result', 'rows', 'saturated', 'saturated_rows', 'saturation_bursts', 'saturation_max_run', 'saturation_pct', 'saturation_runs', 'seeds', 'self_test', 'stale', 'stale_frozen_rows', 'stale_gaps', 'stale_nonincreasing_t', 'stale_rows', 'times', 'triage_seed', 'tuple', 'unsorted', 'v', 'verified', 'warn_only'], ['DataError', 'Sequence', 'append', 'check', 'checks', 'closure', 'directory', 'join', 'max_saturation_pct', 'name', 'r', 'seed', 'self', 'stale_gap_factor', 'str', 'thresholds', 'torque_cap', 'triage', 'type'], []])
        self.assertEqual(self.band_counts, [0, 0, 23, 87, 19, 0])
        self.assertEqual(self.top_elig, [['r', 35, 4.924642864586, 35, 0, 0.018902526071, 0.00181414573], ['triage', 31, 5.099729571144, 31, 0, 0.011361730367, 0.00181414573], ['int', 29, 5.195944886404, 29, 0, 0.007613211032, 0.00181414573], ['str', 26, 5.35348616339, 26, 0, 0.017446665294, 0.00181414573], ['thresholds', 24, 5.46896338081, 24, 0, 0.013704471971, 0.00181414573], ['anomalies', 22, 5.594494262894, 22, 0, 0.009976657874, 0.00181414573], ['float', 20, 5.731997786644, 20, 0, 0.006263140283, 0.00181414573], ['path', 19, 5.805998368088, 19, 0, 0.004411717001, 0.00181414573], ['DataError', 16, 6.053925881531, 16, 0, 0.01416042431, 0.00181414573], ['append', 15, 6.147035285923, 15, 0, 0.012308531953, 0.00181414573]])
        self.assertEqual(self.bot_elig, [['DEFAULT_BURST_ROWS', 3, 8.46896338081, 3, 0, 0.005452705941, 0.00181414573], ['DEFAULT_CLOSURE_FAIL_MM', 3, 8.46896338081, 3, 0, 0.005452705941, 0.00181414573], ['DEFAULT_CLOSURE_WARN_MM', 3, 8.46896338081, 3, 0, 0.005452705941, 0.00181414573], ['DEFAULT_MAX_SATURATION_PCT', 3, 8.46896338081, 3, 0, 0.005452705941, 0.00181414573], ['DEFAULT_STALE_GAP_FACTOR', 3, 8.46896338081, 3, 0, 0.005452705941, 0.00181414573], ['DEFAULT_TORQUE_CAP', 3, 8.46896338081, 3, 0, 0.005452705941, 0.00181414573], ['TORQUE_COLUMNS', 3, 8.46896338081, 3, 0, 0.005452705941, 0.00181414573], ['_runs', 3, 8.46896338081, 3, 0, 0.005452705941, 0.00181414573], ['bad', 3, 8.46896338081, 3, 0, 0.005452705941, 0.00181414573], ['beside_script', 3, 8.46896338081, 3, 0, 0.005452705941, 0.00181414573]])
        self.assertEqual(MD_ANCHORS, [])
        root=pathlib.Path(__file__).resolve().parents[2]
        hits=[]
        for md in root.rglob("*.md"):
            if ".git" in md.parts: continue
            if "identifier-quaternary-escape" in md.read_text(errors="ignore"):
                hits.append(str(md.relative_to(root)))
        self.assertEqual(hits, [])

