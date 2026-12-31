"""Pinned EXPECTED tables and comparator core segment for #9944 identifier-heptaquadragesary-escape
(scripts/analyze_results.py); split from the test module so
source and __pycache__ stay under the 1048576-byte
tracked-inventory threshold. Values unchanged."""
import hashlib, re
bV=("primary","boundary","check","minimal",
 "chrprint")
bE=("primary","boundary","check","minimal",
 "chrprint")
aN=("heptaicosesc",)
a5=("octaicosesc",)
aM=("enneaicosesc",)
a8=("triacontesc",)
aC=("hentriacontesc",)
aG=("dotriacontesc",)
aE=("tritriacontesc",)
an=("hexaquadragesc",)
ac=("pentaquadragesc",)
ad=("tetraquadragesc",)
ay=("triquadragesc",)
av=("duoquadragesc",)
al=("henaquadragesc",)
aQ=("quadragesc",)
ak=("enneatriacontesc",)
ax=("octatriacontesc",)
am=("heptatriacontesc",)
aw=("hexatriacontesc",)
ao=("pentatriacontesc",)
ap=("tetratriacontesc",)
a2=("hexaicosesc",)
aP=("pentaicosesc",)
aD=("icositetresc",)
aO=("icositriesc",)
a3=("icosididesc",)
a4=("icosihenesc",)
bw=("icosaesc",)
a0=("enneaesc",)
be=("octaesc",)
a1=("heptaesc",)
bc=("hexaesc",)
a6=("pentaesc",)
a7=("tetraesc",)
bn=("triesc",)
bl=("duoesc",)
br=("unesc",)
bC=("nonesc",)
bq=("octesc",)
bm=("septesc",)
bD=("senesc",)
bx=("quinesc",)
bf=("quatesc",)
by=("ternesc",)
bv=("descesc","dent")
bB=("binesc",)
bF=("octalesc",)
def bR(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijk"[v%47]);v//=47
 return"".join(reversed(out))
def bK(byte):
 if byte==0:
  return"0"
 out=[];v=byte
 while v:
  out.append("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijk"[v%47]);v//=47
 return"".join(reversed(out))
def ah(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghij"[v%46]);v//=46
 return"".join(reversed(out))
def aa(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghi"[v%45]);v//=45
 return"".join(reversed(out))
def ab(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefgh"[v%44]);v//=44
 return"".join(reversed(out))
def au(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefg"[v%43]);v//=43
 return"".join(reversed(out))
def aq(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdef"[v%42]);v//=42
 return"".join(reversed(out))
def af(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcde"[v%41]);v//=41
 return"".join(reversed(out))
def aL(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcd"[v%40]);v//=40
 return"".join(reversed(out))
def ae(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabc"[v%39]);v//=39
 return"".join(reversed(out))
def at(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZab"[v%38]);v//=38
 return"".join(reversed(out))
def ag(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZa"[v%37]);v//=37
 return"".join(reversed(out))
def ar(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"[v%36]);v//=36
 return"".join(reversed(out))
def ai(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKLMNOPQRSTUVWXY"[v%35]);v//=35
 return"".join(reversed(out))
def aI(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKLMNOPQ"[v%27]);v//=27
 return"".join(reversed(out))
def aW(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKLMNOPQR"[v%28]);v//=28
 return"".join(reversed(out))
def aH(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKLMNOPQRS"[v%29]);v//=29
 return"".join(reversed(out))
def aZ(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKLMNOPQRST"[v%30]);v//=30
 return"".join(reversed(out))
def az(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKLMNOPQRSTU"[v%31]);v//=31
 return"".join(reversed(out))
def aF(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKLMNOPQRSTUV"[v%32]);v//=32
 return"".join(reversed(out))
def aB(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKLMNOPQRSTUVW"[v%33]);v//=33
 return"".join(reversed(out))
def aj(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKLMNOPQRSTUVWX"[v%34]);v//=34
 return"".join(reversed(out))
def aT(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKLMNOP"[v%26]);v//=26
 return"".join(reversed(out))
def aK(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKLMNO"[v%25]);v//=25
 return"".join(reversed(out))
def aA(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKLMN"[v%24]);v//=24
 return"".join(reversed(out))
def aJ(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKLM"[v%23]);v//=23
 return"".join(reversed(out))
def aU(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJKL"[v%22]);v//=22
 return"".join(reversed(out))
def aV(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJK"[v%21]);v//=21
 return"".join(reversed(out))
def bs(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHIJ"[v%20]);v//=20
 return"".join(reversed(out))
def aR(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGHI"[v%19]);v//=19
 return"".join(reversed(out))
def ba(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFGH"[v%18]);v//=18
 return"".join(reversed(out))
def aS(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEFG"[v%17]);v//=17
 return"".join(reversed(out))
def a9(byte):
 out=[];v=byte
 for _ in range(2):
  out.append("0123456789ABCDEF"[v%16]);v//=16
 return"".join(reversed(out))
def aX(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABCDE"[v%15]);v//=15
 return"".join(reversed(out))
def aY(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABCD"[v%14]);v//=14
 return"".join(reversed(out))
def bk(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789ABC"[v%13]);v//=13
 return"".join(reversed(out))
def bg(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789AB"[v%12]);v//=12
 return"".join(reversed(out))
def bp(byte):
 out=[];v=byte
 for _ in range(3):
  out.append("0123456789A"[v%11]);v//=11
 return"".join(reversed(out))
def bz(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%9));v//=9
 return"".join(reversed(out))
def bo(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%8));v//=8
 return"".join(reversed(out))
def bj(byte):
 out=[];v=byte
 for _ in range(3):
  out.append(str(v%7));v//=7
 return"".join(reversed(out))
def bA(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%6));v//=6
 return"".join(reversed(out))
def bt(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%5));v//=5
 return"".join(reversed(out))
def bb(byte):
 out=[];v=byte
 for _ in range(4):
  out.append(str(v%4));v//=4
 return"".join(reversed(out))
def bu(byte):
 out=[];v=byte
 for _ in range(6):
  out.append(str(v%3));v//=3
 return"".join(reversed(out))
def bT(byte,mode):
 if mode=="minimal":
  return"\\x"+bK(byte)
 if mode=="heptaicosesc":
  return"\\a"+aI(byte)
 if mode=="octaicosesc":
  return"\\j"+aW(byte)
 if mode=="enneaicosesc":
  return"\\l"+aH(byte)
 if mode=="triacontesc":
  return"\\m"+aZ(byte)
 if mode=="hentriacontesc":
  return"\\f"+az(byte)
 if mode=="dotriacontesc":
  return"\\r"+aF(byte)
 if mode=="tritriacontesc":
  return"\\b"+aB(byte)
 if mode=="hexaquadragesc":
  return"\\x"+ah(byte)
 if mode=="pentaquadragesc":
  return"\\x"+aa(byte)
 if mode=="tetraquadragesc":
  return"\\x"+ab(byte)
 if mode=="triquadragesc":
  return"\\x"+au(byte)
 if mode=="duoquadragesc":
  return"\\x"+aq(byte)
 if mode=="henaquadragesc":
  return"\\x"+af(byte)
 if mode=="quadragesc":
  return"\\x"+aL(byte)
 if mode=="enneatriacontesc":
  return"\\x"+ae(byte)
 if mode=="octatriacontesc":
  return"\\x"+at(byte)
 if mode=="heptatriacontesc":
  return"\\x"+ag(byte)
 if mode=="hexatriacontesc":
  return"\\x"+ar(byte)
 if mode=="pentatriacontesc":
  return"\\x"+ai(byte)
 if mode=="tetratriacontesc":
  return"\\v"+aj(byte)
 if mode=="hexaicosesc":
  return"\\z"+aT(byte)
 if mode=="pentaicosesc":
  return"\\y"+aK(byte)
 if mode=="icositetresc":
  return"\\k"+aA(byte)
 if mode=="icositriesc":
  return"\\g"+aJ(byte)
 if mode=="icosididesc":
  return"\\v"+aU(byte)
 if mode=="icosihenesc":
  return"\\w"+aV(byte)
 if mode=="icosaesc":
  return"\\i"+bs(byte)
 if mode=="enneaesc":
  return"\\n"+aR(byte)
 if mode=="octaesc":
  return"\\o"+ba(byte)
 if mode=="heptaesc":
  return"\\e"+aS(byte)
 if mode=="hexaesc":
  return"\\h"+a9(byte)
 if mode=="pentaesc":
  return"\\p"+aX(byte)
 if mode=="tetraesc":
  return"\\q"+aY(byte)
 if mode=="triesc":
  return"\\t"+bk(byte)
 if mode=="duoesc":
  return"\\d"+bg(byte)
 if mode=="unesc":
  return"\\u"+bp(byte)
 if mode=="nonesc":
  return"\\9"+bz(byte)
 if mode=="octesc":
  return"\\8"+bo(byte)
 if mode=="septesc":
  return"\\7"+bj(byte)
 if mode=="senesc":
  return"\\6"+bA(byte)
 if mode=="quinesc":
  return"\\5"+bt(byte)
 if mode=="quatesc":
  return"\\q"+bb(byte)
 if mode=="ternesc":
  return"\\t"+bu(byte)
 if mode=="descesc":
  return"\\d%03d"%byte
 if mode=="dent":
  return"&#%d;"%(0x100+byte)
 if mode=="binesc":
  return"\\b"+format(byte,"08b")
 if mode=="hexesc":
  return"\\x%02X"%byte
 if mode=="octalesc":
  return"\\%03o"%byte
 if mode=="shellesc":
  return"$'\\u01%02X'"%byte
 if mode=="regexesc":
  return"\\x{%03X}"%(0x100+byte)
 if mode=="jsesc":
  return"\\u{%03X}"%(0x100+byte)
 if mode=="cssesc":
  return"\\%06X"%(0x100+byte)
 if mode=="hent":
  return"&#x%03X;"%(0x100+byte)
 if mode=="chrprint":
  if 0x20<=byte<=0x7E and byte!=92:
   return chr(byte)
  return"\\x"+bR(byte)
 return"\\x"+bR(byte)
def bJ(data,mode):
 return"".join(bT(byte,mode)for byte in data).encode(
  "ascii")
def bL(mode):
 if mode=="minimal":
  return re.compile(
   rb"\\x(0|[1-9ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijk][0-9ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijk]{0,1})"
   )
 if mode=="heptaicosesc":
  return re.compile(rb"\\a([0-9ABCDEFGHIJKLMNOPQ]{2})")
 if mode=="octaicosesc":
  return re.compile(rb"\\j([0-9ABCDEFGHIJKLMNOPQR]{2})")
 if mode=="enneaicosesc":
  return re.compile(rb"\\l([0-9ABCDEFGHIJKLMNOPQRS]{2})")
 if mode=="triacontesc":
  return re.compile(rb"\\m([0-9ABCDEFGHIJKLMNOPQRST]{2})")
 if mode=="hentriacontesc":
  return re.compile(rb"\\f([0-9ABCDEFGHIJKLMNOPQRSTU]{2})")
 if mode=="dotriacontesc":
  return re.compile(rb"\\r([0-9ABCDEFGHIJKLMNOPQRSTUV]{2})")
 if mode=="tritriacontesc":
  return re.compile(rb"\\b([0-9ABCDEFGHIJKLMNOPQRSTUVW]{2})")
 if mode=="hexaquadragesc":
  return re.compile(rb"\\x([0-9ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghij]{2})"
   )
 if mode=="pentaquadragesc":
  return re.compile(rb"\\x([0-9ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghi]{2})")
 if mode=="tetraquadragesc":
  return re.compile(rb"\\x([0-9ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefgh]{2})")
 if mode=="triquadragesc":
  return re.compile(rb"\\x([0-9ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefg]{2})")
 if mode=="duoquadragesc":
  return re.compile(rb"\\x([0-9ABCDEFGHIJKLMNOPQRSTUVWXYZabcdef]{2})")
 if mode=="henaquadragesc":
  return re.compile(rb"\\x([0-9ABCDEFGHIJKLMNOPQRSTUVWXYZabcde]{2})")
 if mode=="quadragesc":
  return re.compile(rb"\\x([0-9ABCDEFGHIJKLMNOPQRSTUVWXYZabcd]{2})")
 if mode=="enneatriacontesc":
  return re.compile(rb"\\x([0-9ABCDEFGHIJKLMNOPQRSTUVWXYZabc]{2})")
 if mode=="octatriacontesc":
  return re.compile(rb"\\x([0-9ABCDEFGHIJKLMNOPQRSTUVWXYZab]{2})")
 if mode=="heptatriacontesc":
  return re.compile(rb"\\x([0-9ABCDEFGHIJKLMNOPQRSTUVWXYZa]{2})")
 if mode=="hexatriacontesc":
  return re.compile(rb"\\x([0-9ABCDEFGHIJKLMNOPQRSTUVWXYZ]{2})")
 if mode=="pentatriacontesc":
  return re.compile(rb"\\x([0-9ABCDEFGHIJKLMNOPQRSTUVWXY]{2})")
 if mode=="tetratriacontesc":
  return re.compile(rb"\\v([0-9ABCDEFGHIJKLMNOPQRSTUVWX]{2})")
 if mode=="hexaicosesc":
  return re.compile(rb"\\z([0-9ABCDEFGHIJKLMNOP]{2})")
 if mode=="pentaicosesc":
  return re.compile(rb"\\y([0-9ABCDEFGHIJKLMNO]{2})")
 if mode=="icositetresc":
  return re.compile(rb"\\k([0-9ABCDEFGHIJKLMN]{2})")
 if mode=="icositriesc":
  return re.compile(rb"\\g([0-9ABCDEFGHIJKLM]{2})")
 if mode=="icosididesc":
  return re.compile(rb"\\v([0-9ABCDEFGHIJKL]{2})")
 if mode=="icosihenesc":
  return re.compile(rb"\\w([0-9ABCDEFGHIJK]{2})")
 if mode=="icosaesc":
  return re.compile(rb"\\i([0-9ABCDEFGHIJ]{2})")
 if mode=="enneaesc":
  return re.compile(rb"\\n([0-9ABCDEFGHI]{2})")
 if mode=="octaesc":
  return re.compile(rb"\\o([0-9ABCDEFGH]{2})")
 if mode=="heptaesc":
  return re.compile(rb"\\e([0-9ABCDEFG]{2})")
 if mode=="hexaesc":
  return re.compile(rb"\\h([0-9ABCDEF]{2})")
 if mode=="pentaesc":
  return re.compile(rb"\\p([0-9ABCDE]{3})")
 if mode=="tetraesc":
  return re.compile(rb"\\q([0-9ABCD]{3})")
 if mode=="triesc":
  return re.compile(rb"\\t([0-9ABC]{3})")
 if mode=="duoesc":
  return re.compile(rb"\\d([0-9AB]{3})")
 if mode=="unesc":
  return re.compile(rb"\\u([0-9A]{3})")
 if mode=="nonesc":
  return re.compile(rb"\\9([0-8]{3})")
 if mode=="octesc":
  return re.compile(rb"\\8([0-7]{3})")
 if mode=="septesc":
  return re.compile(rb"\\7([0-6]{3})")
 if mode=="senesc":
  return re.compile(rb"\\6([0-5]{4})")
 if mode=="quinesc":
  return re.compile(rb"\\5([0-4]{4})")
 if mode=="quatesc":
  return re.compile(rb"\\q([0-3]{4})")
 if mode=="ternesc":
  return re.compile(rb"\\t([0-2]{6})")
 if mode=="descesc":
  return re.compile(rb"\\d([0-9]{3})")
 if mode=="dent":
  return re.compile(rb"&#([0-9]{3});")
 if mode=="binesc":
  return re.compile(rb"\\b([01]{8})")
 if mode=="hexesc":
  return re.compile(rb"\\x([0-9A-F]{2})")
 if mode=="octalesc":
  return re.compile(rb"\\([0-7]{3})")
 if mode=="shellesc":
  return re.compile(rb"\$'\\u01([0-9A-F]{2})'")
 if mode=="regexesc":
  return re.compile(rb"\\x\{([0-9A-F]{3})\}")
 if mode=="jsesc":
  return re.compile(rb"\\u\{([0-9A-F]{3})\}")
 if mode=="cssesc":
  return re.compile(rb"\\([0-9A-F]{6})")
 if mode=="hent":
  return re.compile(rb"&#x([0-9A-F]{3});")
 return re.compile(rb"\\x([0-9ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijk]{2})"
  )
def bI(m,mode):
 return m.group(1)
def bZ(raw,mode):
 cn=mode in bE
 cE=mode in an
 cr=mode in ac
 cu=mode in ad
 c4=mode in ay
 cV=mode in av
 cC=mode in al
 em=mode in aQ
 cB=mode in ak
 cZ=mode in ax
 cD=mode in am
 cX=mode in aw
 cH=mode in ao
 cI=mode in ap
 dm=mode in aE
 dC=mode in aG
 dk=mode in aC
 e0=mode in a8
 d4=mode in aM
 eT=mode in a5
 ec=mode in aN
 eO=mode in a2
 el=mode in aP
 dl=mode in aD
 eg=mode in aO
 eQ=mode in a3
 eR=mode in a4
 ja=mode in bw
 eK=mode in a0
 fI=mode in be
 eM=mode in a1
 fG=mode in bc
 eV=mode in a6
 eY=mode in a7
 gK=mode in bn
 gw=mode in bl
 hT=mode in br
 k7=mode in bC
 hE=mode in bq
 gH=mode in bm
 lr=mode in bD
 jx=mode in bx
 fM=mode in bf
 jI=mode in by
 iX=mode in bv
 kn=mode in bB
 nG=mode in bF
 if cn:
  dist=[0]*47
 elif cE:
  dist=[0]*46
 elif cr:
  dist=[0]*45
 elif cu:
  dist=[0]*44
 elif c4:
  dist=[0]*43
 elif cV:
  dist=[0]*42
 elif cC:
  dist=[0]*41
 elif em:
  dist=[0]*40
 elif cB:
  dist=[0]*39
 elif cZ:
  dist=[0]*38
 elif cD:
  dist=[0]*37
 elif cX:
  dist=[0]*36
 elif cH:
  dist=[0]*35
 elif cI:
  dist=[0]*34
 elif dm:
  dist=[0]*33
 elif dC:
  dist=[0]*32
 elif dk:
  dist=[0]*31
 elif e0:
  dist=[0]*30
 elif d4:
  dist=[0]*29
 elif eT:
  dist=[0]*28
 elif ec:
  dist=[0]*27
 elif eO:
  dist=[0]*26
 elif el:
  dist=[0]*25
 elif dl:
  dist=[0]*24
 elif eg:
  dist=[0]*23
 elif eQ:
  dist=[0]*22
 elif eR:
  dist=[0]*21
 elif ja:
  dist=[0]*20
 elif eK:
  dist=[0]*19
 elif fI:
  dist=[0]*18
 elif eM:
  dist=[0]*17
 elif fG:
  dist=[0]*16
 elif eV:
  dist=[0]*15
 elif eY:
  dist=[0]*14
 elif gK:
  dist=[0]*13
 elif gw:
  dist=[0]*12
 elif hT:
  dist=[0]*11
 elif k7:
  dist=[0]*9
 elif hE:
  dist=[0]*8
 elif gH:
  dist=[0]*7
 elif lr:
  dist=[0]*6
 elif jx:
  dist=[0]*5
 elif fM:
  dist=[0]*4
 elif jI:
  dist=[0]*3
 elif iX:
  dist=[0]*10
 elif kn:
  dist=[0]*2
 elif nG:
  dist=[0]*8
 else:
  dist=[0]*16
 ent=0;first= -1;x_marker_count=0;heptaquadragesary_digit_count=0;op=0
 hexaquadragesary_digit_count=0;x_count=0;k8=0;o5=0
 pat=bL(mode);i=0
 while i<len(raw):
  m=pat.match(raw,i)
  if m:
   if first<0:
    first=i
   ent+=1;token=m.group(0);digits=bI(m,mode)
   if cn:
    x_marker_count+=token.count(120)
   op+=token.count(92)
   if not cn:
    x_count+=token.count(120)
   if cn:
    heptaquadragesary_digit_count+=len(digits)
    for c in digits:
     dist[46 if c==107 else 45 if c==106 else 44 if c==105 else 43 if c==
      104 else 42 if c==103 else 41 if c==102 else 40 if c==101 else 39
      if c==100 else 38 if c==99 else 37 if c==98 else 36 if c==97 else
      35 if c==90 else 34 if c==89 else 33 if c==88 else 32 if c==87 else
      31 if c==86 else 30 if c==85 else 29 if c==84 else 28 if c==83 else
      27 if c==82 else 26 if c==81 else 25 if c==80 else 24 if c==79 else
      23 if c==78 else 22 if c==77 else 21 if c==76 else 20 if c==75 else
      19 if c==74 else 18 if c==73 else 17 if c==72 else 16 if c==71 else
      15 if c==70 else 14 if c==69 else 13 if c==68 else 12 if c==67 else
      11 if c==66 else 10 if c==65 else c-48]+=1
   elif cE:
    hexaquadragesary_digit_count+=len(digits)
    for c in digits:
     dist[45 if c==106 else 44 if c==105 else 43 if c==104 else 42 if c==
      103 else 41 if c==102 else 40 if c==101 else 39 if c==100 else 38
      if c==99 else 37 if c==98 else 36 if c==97 else 35 if c==90 else 34
      if c==89 else 33 if c==88 else 32 if c==87 else 31 if c==86 else 30
      if c==85 else 29 if c==84 else 28 if c==83 else 27 if c==82 else 26
      if c==81 else 25 if c==80 else 24 if c==79 else 23 if c==78 else 22
      if c==77 else 21 if c==76 else 20 if c==75 else 19 if c==74 else 18
      if c==73 else 17 if c==72 else 16 if c==71 else 15 if c==70 else 14
      if c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66 else 10
      if c==65 else c-48]+=1
   elif cr:
    for c in digits:
     dist[44 if c==105 else 43 if c==104 else 42 if c==103 else 41 if c==
      102 else 40 if c==101 else 39 if c==100 else 38 if c==99 else 37 if
      c==98 else 36 if c==97 else 35 if c==90 else 34 if c==89 else 33 if
      c==88 else 32 if c==87 else 31 if c==86 else 30 if c==85 else 29 if
      c==84 else 28 if c==83 else 27 if c==82 else 26 if c==81 else 25 if
      c==80 else 24 if c==79 else 23 if c==78 else 22 if c==77 else 21 if
      c==76 else 20 if c==75 else 19 if c==74 else 18 if c==73 else 17 if
      c==72 else 16 if c==71 else 15 if c==70 else 14 if c==69 else 13 if
      c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif cu:
    for c in digits:
     dist[43 if c==104 else 42 if c==103 else 41 if c==102 else 40 if c==
      101 else 39 if c==100 else 38 if c==99 else 37 if c==98 else 36 if
      c==97 else 35 if c==90 else 34 if c==89 else 33 if c==88 else 32 if
      c==87 else 31 if c==86 else 30 if c==85 else 29 if c==84 else 28 if
      c==83 else 27 if c==82 else 26 if c==81 else 25 if c==80 else 24 if
      c==79 else 23 if c==78 else 22 if c==77 else 21 if c==76 else 20 if
      c==75 else 19 if c==74 else 18 if c==73 else 17 if c==72 else 16 if
      c==71 else 15 if c==70 else 14 if c==69 else 13 if c==68 else 12 if
      c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif c4:
    for c in digits:
     dist[42 if c==103 else 41 if c==102 else 40 if c==101 else 39 if c==
      100 else 38 if c==99 else 37 if c==98 else 36 if c==97 else 35 if c
      ==90 else 34 if c==89 else 33 if c==88 else 32 if c==87 else 31 if
      c==86 else 30 if c==85 else 29 if c==84 else 28 if c==83 else 27 if
      c==82 else 26 if c==81 else 25 if c==80 else 24 if c==79 else 23 if
      c==78 else 22 if c==77 else 21 if c==76 else 20 if c==75 else 19 if
      c==74 else 18 if c==73 else 17 if c==72 else 16 if c==71 else 15 if
      c==70 else 14 if c==69 else 13 if c==68 else 12 if c==67 else 11 if
      c==66 else 10 if c==65 else c-48]+=1
   elif cV:
    for c in digits:
     dist[41 if c==102 else 40 if c==101 else 39 if c==100 else 38 if c==
      99 else 37 if c==98 else 36 if c==97 else 35 if c==90 else 34 if c
      ==89 else 33 if c==88 else 32 if c==87 else 31 if c==86 else 30 if
      c==85 else 29 if c==84 else 28 if c==83 else 27 if c==82 else 26 if
      c==81 else 25 if c==80 else 24 if c==79 else 23 if c==78 else 22 if
      c==77 else 21 if c==76 else 20 if c==75 else 19 if c==74 else 18 if
      c==73 else 17 if c==72 else 16 if c==71 else 15 if c==70 else 14 if
      c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if
      c==65 else c-48]+=1
   elif cC:
    for c in digits:
     dist[40 if c==101 else 39 if c==100 else 38 if c==99 else 37 if c==
      98 else 36 if c==97 else 35 if c==90 else 34 if c==89 else 33 if c
      ==88 else 32 if c==87 else 31 if c==86 else 30 if c==85 else 29 if
      c==84 else 28 if c==83 else 27 if c==82 else 26 if c==81 else 25 if
      c==80 else 24 if c==79 else 23 if c==78 else 22 if c==77 else 21 if
      c==76 else 20 if c==75 else 19 if c==74 else 18 if c==73 else 17 if
      c==72 else 16 if c==71 else 15 if c==70 else 14 if c==69 else 13 if
      c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif em:
    for c in digits:
     dist[39 if c==100 else 38 if c==99 else 37 if c==98 else 36 if c==97
      else 35 if c==90 else 34 if c==89 else 33 if c==88 else 32 if c==87
      else 31 if c==86 else 30 if c==85 else 29 if c==84 else 28 if c==83
      else 27 if c==82 else 26 if c==81 else 25 if c==80 else 24 if c==79
      else 23 if c==78 else 22 if c==77 else 21 if c==76 else 20 if c==75
      else 19 if c==74 else 18 if c==73 else 17 if c==72 else 16 if c==71
      else 15 if c==70 else 14 if c==69 else 13 if c==68 else 12 if c==67
      else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif cB:
    for c in digits:
     dist[38 if c==99 else 37 if c==98 else 36 if c==97 else 35 if c==90
      else 34 if c==89 else 33 if c==88 else 32 if c==87 else 31 if c==86
      else 30 if c==85 else 29 if c==84 else 28 if c==83 else 27 if c==82
      else 26 if c==81 else 25 if c==80 else 24 if c==79 else 23 if c==78
      else 22 if c==77 else 21 if c==76 else 20 if c==75 else 19 if c==74
      else 18 if c==73 else 17 if c==72 else 16 if c==71 else 15 if c==70
      else 14 if c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66
      else 10 if c==65 else c-48]+=1
   elif cZ:
    for c in digits:
     dist[37 if c==98 else 36 if c==97 else 35 if c==90 else 34 if c==89
      else 33 if c==88 else 32 if c==87 else 31 if c==86 else 30 if c==85
      else 29 if c==84 else 28 if c==83 else 27 if c==82 else 26 if c==81
      else 25 if c==80 else 24 if c==79 else 23 if c==78 else 22 if c==77
      else 21 if c==76 else 20 if c==75 else 19 if c==74 else 18 if c==73
      else 17 if c==72 else 16 if c==71 else 15 if c==70 else 14 if c==69
      else 13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif cD:
    for c in digits:
     dist[36 if c==97 else 35 if c==90 else 34 if c==89 else 33 if c==88
      else 32 if c==87 else 31 if c==86 else 30 if c==85 else 29 if c==84
      else 28 if c==83 else 27 if c==82 else 26 if c==81 else 25 if c==80
      else 24 if c==79 else 23 if c==78 else 22 if c==77 else 21 if c==76
      else 20 if c==75 else 19 if c==74 else 18 if c==73 else 17 if c==72
      else 16 if c==71 else 15 if c==70 else 14 if c==69 else 13 if c==68
      else 12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif cX:
    for c in digits:
     dist[35 if c==90 else 34 if c==89 else 33 if c==88 else 32 if c==87
      else 31 if c==86 else 30 if c==85 else 29 if c==84 else 28 if c==83
      else 27 if c==82 else 26 if c==81 else 25 if c==80 else 24 if c==79
      else 23 if c==78 else 22 if c==77 else 21 if c==76 else 20 if c==75
      else 19 if c==74 else 18 if c==73 else 17 if c==72 else 16 if c==71
      else 15 if c==70 else 14 if c==69 else 13 if c==68 else 12 if c==67
      else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif cH:
    for c in digits:
     dist[34 if c==89 else 33 if c==88 else 32 if c==87 else 31 if c==86
      else 30 if c==85 else 29 if c==84 else 28 if c==83 else 27 if c==82
      else 26 if c==81 else 25 if c==80 else 24 if c==79 else 23 if c==78
      else 22 if c==77 else 21 if c==76 else 20 if c==75 else 19 if c==74
      else 18 if c==73 else 17 if c==72 else 16 if c==71 else 15 if c==70
      else 14 if c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66
      else 10 if c==65 else c-48]+=1
   elif cI:
    for c in digits:
     dist[33 if c==88 else 32 if c==87 else 31 if c==86 else 30 if c==85
      else 29 if c==84 else 28 if c==83 else 27 if c==82 else 26 if c==81
      else 25 if c==80 else 24 if c==79 else 23 if c==78 else 22 if c==77
      else 21 if c==76 else 20 if c==75 else 19 if c==74 else 18 if c==73
      else 17 if c==72 else 16 if c==71 else 15 if c==70 else 14 if c==69
      else 13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif dm:
    for c in digits:
     dist[32 if c==87 else 31 if c==86 else 30 if c==85 else 29 if c==84
      else 28 if c==83 else 27 if c==82 else 26 if c==81 else 25 if c==80
      else 24 if c==79 else 23 if c==78 else 22 if c==77 else 21 if c==76
      else 20 if c==75 else 19 if c==74 else 18 if c==73 else 17 if c==72
      else 16 if c==71 else 15 if c==70 else 14 if c==69 else 13 if c==68
      else 12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif dC:
    for c in digits:
     dist[31 if c==86 else 30 if c==85 else 29 if c==84 else 28 if c==83
      else 27 if c==82 else 26 if c==81 else 25 if c==80 else 24 if c==79
      else 23 if c==78 else 22 if c==77 else 21 if c==76 else 20 if c==75
      else 19 if c==74 else 18 if c==73 else 17 if c==72 else 16 if c==71
      else 15 if c==70 else 14 if c==69 else 13 if c==68 else 12 if c==67
      else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif dk:
    for c in digits:
     dist[30 if c==85 else 29 if c==84 else 28 if c==83 else 27 if c==82
      else 26 if c==81 else 25 if c==80 else 24 if c==79 else 23 if c==78
      else 22 if c==77 else 21 if c==76 else 20 if c==75 else 19 if c==74
      else 18 if c==73 else 17 if c==72 else 16 if c==71 else 15 if c==70
      else 14 if c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66
      else 10 if c==65 else c-48]+=1
   elif e0:
    for c in digits:
     dist[29 if c==84 else 28 if c==83 else 27 if c==82 else 26 if c==81
      else 25 if c==80 else 24 if c==79 else 23 if c==78 else 22 if c==77
      else 21 if c==76 else 20 if c==75 else 19 if c==74 else 18 if c==73
      else 17 if c==72 else 16 if c==71 else 15 if c==70 else 14 if c==69
      else 13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif d4:
    for c in digits:
     dist[28 if c==83 else 27 if c==82 else 26 if c==81 else 25 if c==80
      else 24 if c==79 else 23 if c==78 else 22 if c==77 else 21 if c==76
      else 20 if c==75 else 19 if c==74 else 18 if c==73 else 17 if c==72
      else 16 if c==71 else 15 if c==70 else 14 if c==69 else 13 if c==68
      else 12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif eT:
    for c in digits:
     dist[27 if c==82 else 26 if c==81 else 25 if c==80 else 24 if c==79
      else 23 if c==78 else 22 if c==77 else 21 if c==76 else 20 if c==75
      else 19 if c==74 else 18 if c==73 else 17 if c==72 else 16 if c==71
      else 15 if c==70 else 14 if c==69 else 13 if c==68 else 12 if c==67
      else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif ec:
    for c in digits:
     dist[26 if c==81 else 25 if c==80 else 24 if c==79 else 23 if c==78
      else 22 if c==77 else 21 if c==76 else 20 if c==75 else 19 if c==74
      else 18 if c==73 else 17 if c==72 else 16 if c==71 else 15 if c==70
      else 14 if c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66
      else 10 if c==65 else c-48]+=1
   elif eO:
    for c in digits:
     dist[25 if c==80 else 24 if c==79 else 23 if c==78 else 22 if c==77
      else 21 if c==76 else 20 if c==75 else 19 if c==74 else 18 if c==73
      else 17 if c==72 else 16 if c==71 else 15 if c==70 else 14 if c==69
      else 13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif el:
    for c in digits:
     dist[24 if c==79 else 23 if c==78 else 22 if c==77 else 21 if c==76
      else 20 if c==75 else 19 if c==74 else 18 if c==73 else 17 if c==72
      else 16 if c==71 else 15 if c==70 else 14 if c==69 else 13 if c==68
      else 12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif dl:
    for c in digits:
     dist[23 if c==78 else 22 if c==77 else 21 if c==76 else 20 if c==75
      else 19 if c==74 else 18 if c==73 else 17 if c==72 else 16 if c==71
      else 15 if c==70 else 14 if c==69 else 13 if c==68 else 12 if c==67
      else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif eg:
    for c in digits:
     dist[22 if c==77 else 21 if c==76 else 20 if c==75 else 19 if c==74
      else 18 if c==73 else 17 if c==72 else 16 if c==71 else 15 if c==70
      else 14 if c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66
      else 10 if c==65 else c-48]+=1
   elif eQ:
    for c in digits:
     dist[21 if c==76 else 20 if c==75 else 19 if c==74 else 18 if c==73
      else 17 if c==72 else 16 if c==71 else 15 if c==70 else 14 if c==69
      else 13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif eR:
    for c in digits:
     dist[20 if c==75 else 19 if c==74 else 18 if c==73 else 17 if c==72
      else 16 if c==71 else 15 if c==70 else 14 if c==69 else 13 if c==68
      else 12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif ja:
    for c in digits:
     dist[19 if c==74 else 18 if c==73 else 17 if c==72 else 16 if c==71
      else 15 if c==70 else 14 if c==69 else 13 if c==68 else 12 if c==67
      else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif eK:
    for c in digits:
     dist[18 if c==73 else 17 if c==72 else 16 if c==71 else 15 if c==70
      else 14 if c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66
      else 10 if c==65 else c-48]+=1
   elif fI:
    for c in digits:
     dist[17 if c==72 else 16 if c==71 else 15 if c==70 else 14 if c==69
      else 13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif eM:
    for c in digits:
     dist[16 if c==71 else 15 if c==70 else 14 if c==69 else 13 if c==68
      else 12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif fG:
    for c in digits:
     dist[15 if c==70 else 14 if c==69 else 13 if c==68 else 12 if c==67
      else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif eV:
    for c in digits:
     dist[14 if c==69 else 13 if c==68 else 12 if c==67 else 11 if c==66
      else 10 if c==65 else c-48]+=1
   elif eY:
    for c in digits:
     dist[13 if c==68 else 12 if c==67 else 11 if c==66 else 10 if c==65
      else c-48]+=1
   elif gK:
    for c in digits:
     dist[12 if c==67 else 11 if c==66 else 10 if c==65 else c-48]+=1
   elif gw:
    for c in digits:
     dist[11 if c==66 else 10 if c==65 else c-48]+=1
   elif hT:
    for c in digits:
     dist[10 if c==65 else c-48]+=1
   elif k7:
    for c in digits:
     dist[c-48]+=1
   elif hE:
    for c in digits:
     dist[c-48]+=1
   elif gH:
    for c in digits:
     dist[c-48]+=1
   elif lr:
    for c in digits:
     dist[c-48]+=1
   elif jx:
    for c in digits:
     dist[c-48]+=1
   elif fM:
    for c in digits:
     dist[c-48]+=1
   elif jI:
    for c in digits:
     dist[c-48]+=1
   elif iX:
    for c in digits:
     dist[c-48]+=1
   elif kn:
    dist[0]+=digits.count(48);dist[1]+=digits.count(49)
   elif nG:
    k8+=len(digits)
    for c in digits:
     dist[c-48]+=1
   else:
    o5+=len(digits)
    for c in digits:
     dist[int(chr(c),16)]+=1
   i=m.end()
  else:
   i+=1
 other=len(raw)-x_marker_count-heptaquadragesary_digit_count-op-hexaquadragesary_digit_count\
  -x_count-k8-o5
 total_digit_count=heptaquadragesary_digit_count+hexaquadragesary_digit_count\
  +k8+o5
 return(x_marker_count,heptaquadragesary_digit_count,op,
  hexaquadragesary_digit_count,x_count,k8,ent,first,o5,
  tuple(dist),other,total_digit_count)
def bH(data,mode,line_size,eol):
 raw=bJ(data,mode)
 (x_marker_count,heptaquadragesary_digit_count,op,
  hexaquadragesary_digit_count,x_count,k8,ent,first,o5,
  dist,other,total_digit_count)=bZ(raw,mode)
 if mode=="boundary"and line_size:
  lines=[];cur=b""
  for byte in data:
   tok=bT(byte,mode).encode("ascii")
   if cur and len(cur)+len(tok)>line_size:
    lines.append(cur);cur=tok
   else:
    cur+=tok
  if cur:
   lines.append(cur)
 elif line_size:
  lines=[raw[i:i+line_size]for i in range(0,len(raw),line_size)]
 else:
  lines=[raw]if raw else[]
 pI=len(lines)-1 if lines else 0;body=eol.join(lines);encoded_chars=len(raw)
 phys=[len(r)for r in lines]
 stats=(x_marker_count,heptaquadragesary_digit_count,op,
  hexaquadragesary_digit_count,x_count,k8,ent,first,pI,
  encoded_chars,max(phys)if phys else 0,round(sum(phys)/len(phys),12)if
  phys else 0.0,o5,dist,other,total_digit_count)
 return body,encoded_chars,stats,lines
def bS(payload,alphabet_mode,line_size,eol):
 data=payload
 if alphabet_mode=="check":
  digest=hashlib.sha256(hashlib.sha256(payload).digest()).digest()
  data=payload+digest[:4]
 return bH(data,alphabet_mode,line_size,eol)
def bG(body,mode,line_size,eol,pg):
 if not body:
  return b""if not pg else None
 q8=[];pos=0
 for idx,ln in enumerate(pg):
  th=body[pos:pos+ln]
  if len(th)!=ln:
   return None
  pos+=ln;q8.append(th)
  if eol:
   if body[pos:pos+len(eol)]!=eol:
    return None
   pos+=len(eol)
 if pos!=len(body):
  return None
 for row in q8:
  if line_size and len(row)>line_size:
   return None
  if mode!="chrprint"and row[-1:]in(b" ",b"\t"):
   return None
 text=b"".join(q8)
 if any(c>=128 for c in text):
  return None
 out=bytearray();i=0;pat=bL(mode)
 while i<len(text):
  m=pat.match(text,i)
  if m:
   digits=bI(m,mode)
   if mode in bV:
    value=0
    for _ch in digits.decode("ascii"):
     value=value*47+"0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghijk".index(
      _ch)
   elif mode in an:
    value=0
    for _ch in digits.decode("ascii"):
     value=value*46+"0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghij".index(
      _ch)
   elif mode in ac:
    value=0
    for _ch in digits.decode("ascii"):
     value=value*45+"0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefghi".index(
      _ch)
   elif mode in ad:
    value=0
    for _ch in digits.decode("ascii"):
     value=value*44+"0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefgh".index(
      _ch)
   elif mode in ay:
    value=0
    for _ch in digits.decode("ascii"):
     value=value*43+"0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdefg".index(
      _ch)
   elif mode in av:
    value=0
    for _ch in digits.decode("ascii"):
     value=value*42+"0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcdef".index(
      _ch)
   elif mode in al:
    value=0
    for _ch in digits.decode("ascii"):
     value=value*41+"0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcde".index(
      _ch)
   elif mode in aQ:
    value=0
    for _ch in digits.decode("ascii"):
     value=value*40+"0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ""abcd".index(
      _ch)
   elif mode in ak:
    value=0
    for _ch in digits.decode("ascii"):
     value=value*39+"0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ""abc".index(_ch
      )
   elif mode in ax:
    value=0
    for _ch in digits.decode("ascii"):
     value=value*38+"0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ""ab".index(_ch)
   elif mode in am:
    value=0
    for _ch in digits.decode("ascii"):
     value=value*37+"0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ""a".index(_ch)
   elif mode in aw:
    value=int(digits,36)
   elif mode in ao:
    value=int(digits,35)
   elif mode in ap:
    value=int(digits,34)
   elif mode in aE:
    value=int(digits,33)
   elif mode in aG:
    value=int(digits,32)
   elif mode in aC:
    value=int(digits,31)
   elif mode in a8:
    value=int(digits,30)
   elif mode in aM:
    value=int(digits,29)
   elif mode in a5:
    value=int(digits,28)
   elif mode in aN:
    value=int(digits,27)
   elif mode in a2:
    value=int(digits,26)
   elif mode in aP:
    value=int(digits,25)
   elif mode in aD:
    value=int(digits,24)
   elif mode in aO:
    value=int(digits,23)
   elif mode in a3:
    value=int(digits,22)
   elif mode in a4:
    value=int(digits,21)
   elif mode in bw:
    value=int(digits,20)
   elif mode in a0:
    value=int(digits,19)
   elif mode in be:
    value=int(digits,18)
   elif mode in a1:
    value=int(digits,17)
   elif mode in bc:
    value=int(digits,16)
   elif mode in a6:
    value=int(digits,15)
   elif mode in a7:
    value=int(digits,14)
   elif mode in bn:
    value=int(digits,13)
   elif mode in bl:
    value=int(digits,12)
   elif mode in br:
    value=int(digits,11)
   elif mode in bC:
    value=int(digits,9)
   elif mode in bq:
    value=int(digits,8)
   elif mode in bm:
    value=int(digits,7)
   elif mode in bD:
    value=int(digits,6)
   elif mode in bx:
    value=int(digits,5)
   elif mode in bf:
    value=int(digits,4)
   elif mode in by:
    value=int(digits,3)
   elif mode=="descesc":
    value=int(digits,10)
   elif mode=="dent":
    value=int(digits,10)-0x100
   elif mode in bB:
    value=int(digits,2)
   elif mode in("regexesc","jsesc","cssesc","hent"):
    value=int(digits,16)-0x100
   elif mode in bF:
    value=int(digits,8)
   else:
    value=int(digits,16)
   if value<0 or value>255:
    return None
   out.append(value);i=m.end()
  elif mode=="chrprint":
   c=text[i]
   if not(0x20<=c<=0x7E)or c==92:
    return None
   out.append(c);i+=1
  else:
   return None
 back=bytes(out)
 again,_c,_s,_l=bH(back,mode,line_size,eol)
 expect=again+(eol if _l else b"")
 if expect!=body:
  return None
 return back
EXPECTED_TOTAL=1166
EXPECTED_DISTINCT=185
EXPECTED_MAX_FREQUENCY=104
EXPECTED_MAX_SORTED=['report']
EXPECTED_MIN_FREQUENCY=1
EXPECTED_MIN_SORTED=['Iterable','JSONDecodeError','SystemExit',
 'ValueError','__file__','absolute','all','asdict','colno','dataclass',
 'description','dumps','encoding','expanduser','extend','file',
 'glob_module','hashlib','hexdigest','indent','isfinite','lineno','ljust'
 ,'loads','lower','math','max','msg','nargs','parse_args','property',
 'range','read_bytes','read_text','rstrip','search','setattr',
 'setdefault','sha256','stderr','strict_warnings','sys','values']
EXPECTED_PLUGIN=(4.549927325437,6.564157588813,1.976008330498,
 94.625531195862,0.871574175764,0.128425824236,0.670428499642)
EXPECTED_HEPTAQUADRAGESARY=((38928,33.385934819897,8.0,26.821777231085,
 5.086095872652,0.196614461276,31274.192251444598,29600,9328,
 0.760378133991,0.239621866009,1166,1166,0,0,1,2,0,1166,1.0,1.0,0.0,(0.0,
 0.0,0,0,0.0),(0.0,0.0,0,0,0.0),(8.0,8.0,8,8,0.0),(),(),(),(('literal',
 1166,1.0),),(('header',216,0.005548705302),('header_crlf',16,
 0.000411015208),('x_marker_chars',9328,0.239621866009),(
 'heptaquadragesary_digit_chars',18656,0.479243732018),('backslash_chars'
 ,9328,0.239621866009),('hexaquadragesary_digit_chars',0,0.0),('x_chars',
 0,0.0),('octal_digit_chars',0,0.0),('hex_digit_chars',0,0.0),(
 'other_body_chars',0,0.0),('line_crlfs',1152,0.029593094945),(
 'final_crlf',16,0.000411015208),('footer',200,0.005137690095),(
 'footer_crlf',16,0.000411015208)),(8,64,64),(1,2,0),(1166,1,1166),((
 'report',104),('error',44),('name',36),('r',32),('cubes',30),('path',30)
 ,('value',30),('data',26),('color',23),('get',23)),(('Iterable',1),(
 'JSONDecodeError',1),('SystemExit',1),('ValueError',1),('__file__',1),(
 'absolute',1),('all',1),('asdict',1),('colno',1),('dataclass',1)),(True,
 1166,38928,0),(('fixed_length',9328.0,-29600.0,0.239621866009),('stored'
 ,9336.0,-29592.0,0.239827373613),('byte_8n',9328.0,-29600.0,
 0.239621866009)),(('ml_2',0,0.0),('ml_3',0,0.0),('ml_4_6',0,0.0),(
 'ml_7_12',0,0.0),('ml_13_32',0,0.0),('ml_33_plus',0,0.0)),(('of_1',0,0.0
 ),('of_2',0,0.0),('of_3_4',0,0.0),('of_5_8',0,0.0),('of_9_32',0,0.0),(
 'of_33_plus',0,0.0)),(('entry',1,1.0),('header_block',2,2.0),(
 'extra_block',0,0.0),('token',1166,1.0),('literal',1166,1.0),(
 'rep_match',0,0.0),('explicit_match',0,0.0),('match',0,0.0),('covered',
 1166,1.0)),(64,64,0,29),((0,1166,'icosididary','wlit',1166,232,9328,0,
 1166),),(216,29600,576,88,0,72,9328,1166,29600,0.760378133991,4866,1,0,1
 ,11,9328,0,576,0,4866,(73,68,69,78,84,73,70,73,69,82,83),1,(('header',29
 ),('data_bytes',1166),('lines',73),('encoded_chars',4664),('line_breaks'
 ,72),('escape_count',1166),('text_bytes',4866),('x_marker_count',1166),(
 'heptaquadragesary_digit_count',2332),('backslase_count',1166),(
 'hexaquadragesary_digit_count',0),('x_count',0),('octal_digit_count',0),
 ('first_escape_pos',0),('max_line_len',64),('mean_line_len',
 63.890410958904),('hex_digit_count',0),('digit_distribution',(276,314,
 344,352,115,30,19,19,12,15,22,23,14,33,29,10,49,16,43,9,14,14,8,31,20,13
 ,26,18,17,19,42,16,21,21,29,14,34,12,26,40,9,29,17,15,18,48,17)),(
 'other_body_chars',0),('body_chars',4664),('total_digit_count',2332)),
 1166,1238,1238,72,2,0,('-----BEGIN IDENTIFIERS-----','IDENTIFIERS',64,
 'primary',64,1166,73,29,4664,72,0,4866,4664,73,1166,27,27,4866,64,'wlit'
 ,29,0),((73,68,69,78,84,73,70,73,69,82,83),(45,45,45,45,45,66,69,71,73,
 78),(54,52),(45,45,45,45,45,66,69,71,73,78,32,73,68,69,78,84,73,70,73,69
 ,82,83,45,45,45,45,45),(45,45,45,45,45,69,78,68,32,73,68,69,78,84,73,70,
 73,69,82,83,45,45,45,45,45),(45,45,45,45,45,69,78,68)),(73,4664,72,4664)
 ,((45,45,45,45,45,69,78,68,32,73,68,69,78,84,73,70,73,69,82,83,45,45,45,
 45,45,13,10),(73,68,69,78,84,73,70,73,69,82,83)),('-----BEGIN',),11,64,
 29,0,'IDENTIFIERS',(0,11,0))),(('heptaquadragesary',38928.0,0.0,1.0,0.0,
 1.0),('hexaquadragesary',38928.0,0.0,1.0,0.0,1.0),('pentaquadragesary',
 38928.0,0.0,1.0,0.0,1.0),('tetraquadragesary',38928.0,0.0,1.0,0.0,1.0),(
 'triquadragesary',38928.0,0.0,1.0,0.0,1.0),('duoquadragesary',38928.0,
 0.0,1.0,0.0,1.0),('henaquadragesary',38928.0,0.0,1.0,0.0,1.0),(
 'quadragesary',38928.0,0.0,1.0,0.0,1.0),('enneatriacontary',38928.0,0.0,
 1.0,0.0,1.0),('octatriacontary',38928.0,0.0,1.0,0.0,1.0),(
 'heptatriacontary',38928.0,0.0,1.0,0.0,1.0),('hexatriacontary',38928.0,
 0.0,1.0,0.0,1.0),('pentatriacontary',38928.0,0.0,1.0,0.0,1.0),(
 'tetratriacontary',38928.0,0.0,1.0,0.0,1.0),('tritriacontary',38928.0,
 0.0,1.0,0.0,1.0),('dotriacontary',38928.0,0.0,1.0,0.0,1.0),(
 'hentriacontary',38928.0,0.0,1.0,0.0,1.0),('triacontary',38928.0,0.0,1.0
 ,0.0,1.0),('enneaicosary',38928.0,0.0,1.0,0.0,1.0),('octaicosary',
 38928.0,0.0,1.0,0.0,1.0),('heptaicosary',38928.0,0.0,1.0,0.0,1.0),(
 'hexaicosary',38928.0,0.0,1.0,0.0,1.0),('pentaicosary',38928.0,0.0,1.0,
 0.0,1.0),('icositetradary',38928.0,0.0,1.0,0.0,1.0),('icositridary',
 38928.0,0.0,1.0,0.0,1.0),('icosididary',38928.0,0.0,1.0,0.0,1.0),(
 'icosihenary',38928.0,0.0,1.0,0.0,1.0),('icosary',38928.0,0.0,1.0,0.0,
 1.0),('enneadecary',38928.0,0.0,1.0,0.0,1.0),('octodecary',38928.0,0.0,
 1.0,0.0,1.0),('heptadecary',38928.0,0.0,1.0,0.0,1.0),('hexadecary',
 38928.0,0.0,1.0,0.0,1.0),('pentadecary',48560.0,-9632.0,0.801647446458,
 9632.0,1.247431154953),('tetradecary',48560.0,-9632.0,0.801647446458,
 9632.0,1.247431154953),('tridecary',48560.0,-9632.0,0.801647446458,
 9632.0,1.247431154953),('duodecary',48560.0,-9632.0,0.801647446458,
 9632.0,1.247431154953),('undecary',48560.0,-9632.0,0.801647446458,9632.0
 ,1.247431154953),('nonary',48560.0,-9632.0,0.801647446458,9632.0,
 1.247431154953),('octonary',48560.0,-9632.0,0.801647446458,9632.0,
 1.247431154953),('septenary',48560.0,-9632.0,0.801647446458,9632.0,
 1.247431154953),('senary',58176.0,-19248.0,0.669141914191,19248.0,
 1.494451294698),('quinary',58176.0,-19248.0,0.669141914191,19248.0,
 1.494451294698),('quaternary',58176.0,-19248.0,0.669141914191,19248.0,
 1.494451294698),('ternary',77408.0,-38480.0,0.502893757751,38480.0,
 1.988491574188),('decimal',48560.0,-9632.0,0.801647446458,9632.0,
 1.247431154953),('binary',96656.0,-57728.0,0.402747889422,57728.0,
 2.482942868886),('hex',38928.0,0.0,1.0,0.0,1.0),('octal',38928.0,0.0,1.0
 ,0.0,1.0),('shell',87024.0,-48096.0,0.447324875896,48096.0,
 2.235511713933),('regex',67792.0,-28864.0,0.574227047439,28864.0,
 1.741471434443),('js',67792.0,-28864.0,0.574227047439,28864.0,
 1.741471434443),('css',67792.0,-28864.0,0.574227047439,28864.0,
 1.741471434443),('hent',67792.0,-28864.0,0.574227047439,28864.0,
 1.741471434443),('uesc',58176.0,-19248.0,0.669141914191,19248.0,
 1.494451294698),('utf7',26128.0,12800.0,1.489895897122,-12800.0,
 0.67118783395),('puny',13832.0,25096.0,2.814343551186,-25096.0,
 0.355322646938),('pct',23136.0,15792.0,1.682572614108,-15792.0,
 0.594327990136),('qp',19456.0,19472.0,2.000822368421,-19472.0,
 0.499794492396),('base91',12296.0,26632.0,3.165907612232,-26632.0,
 0.315865187012),('z85',12496.0,26432.0,3.1152368758,-26432.0,
 0.321002877106),('base45',14888.0,24040.0,2.614723267061,-24040.0,
 0.382449650637),('base62',13376.0,25552.0,2.91028708134,-25552.0,
 0.343608713522),('base58',13584.0,25344.0,2.865724381625,-25344.0,
 0.348951911221),('base85',12480.0,26448.0,3.119230769231,-26448.0,
 0.320591861899),('base16',19696.0,19232.0,1.976441917141,-19232.0,
 0.50595972051),('base32',15904.0,23024.0,2.4476861167,-23024.0,
 0.408549116317),('base64',13296.0,25632.0,2.927797833935,-25632.0,
 0.341553637485),('yenc',10144.0,28784.0,3.837539432177,-28784.0,
 0.260583641595),('xxe',13120.0,25808.0,2.967073170732,-25808.0,
 0.337032470201),('uue',13120.0,25808.0,2.967073170732,-25808.0,
 0.337032470201),('hqx',13496.0,25432.0,2.884410195614,-25432.0,
 0.346691327579),('hog',9520.0,29408.0,4.089075630252,-29408.0,
 0.2445540485),('grp',9584.0,29344.0,4.061769616027,-29344.0,
 0.24619810933),('wad',9552.0,29376.0,4.075376884422,-29376.0,
 0.245376078915),('pak',9936.0,28992.0,3.917874396135,-28992.0,
 0.255240443896),('zoo',10048.0,28880.0,3.874203821656,-28880.0,
 0.258117550349),('arc',9576.0,29352.0,4.065162907268,-29352.0,
 0.245992601726),('lha',9640.0,29288.0,4.038174273859,-29288.0,
 0.247636662557),('arj',10240.0,28688.0,3.8015625,-28688.0,0.26304973284)
 ,('cab',9968.0,28960.0,3.905296950241,-28960.0,0.256062474312),('rar',
 9736.0,29192.0,3.998356614626,-29192.0,0.250102753802),('ar',9872.0,
 29056.0,3.943273905997,-29056.0,0.253596383066),('cpio',12288.0,26640.0,
 3.16796875,-26640.0,0.315659679408),('tar',81920.0,-42992.0,0.4751953125
 ,42992.0,2.104397862721),('7z',10144.0,28784.0,3.837539432177,-28784.0,
 0.260583641595),('zip',8600.0,30328.0,4.526511627907,-30328.0,
 0.220920674065),('zlib',7688.0,31240.0,5.063475546306,-31240.0,
 0.197492807234),('gzip',7784.0,31144.0,5.001027749229,-31144.0,
 0.199958898479),('xz',9792.0,29136.0,3.975490196078,-29136.0,
 0.251541307028),('bzip2',8335.0,30593.0,4.670425914817,-30593.0,
 0.21411323469),('lzx',7664.0,31264.0,5.079331941545,-31264.0,
 0.196876284423),('lznt1',8960.0,29968.0,4.344642857143,-29968.0,
 0.230168516235),('lzrw',8944.0,29984.0,4.352415026834,-29984.0,
 0.229757501028),('lzjb',8960.0,29968.0,4.344642857143,-29968.0,
 0.230168516235),('lzf',8664.0,30264.0,4.493074792244,-30264.0,
 0.222564734895),('lzma',10262.0,28666.0,3.793412590138,-28666.0,
 0.263614878751),('lzo',8704.0,30224.0,4.472426470588,-30224.0,
 0.223592272914),('snappy',8648.0,30280.0,4.50138760407,-30280.0,
 0.222153719688),('lz4',8920.0,30008.0,4.364125560538,-30008.0,
 0.229140978216),('zstd',8387.0,30541.0,4.641468940026,-30541.0,
 0.215449034114),('brotli',10549.0,28379.0,3.690207602616,-28379.0,
 0.270987464036),('deflate',7785.0,31143.0,5.000385356455,-31143.0,
 0.19998458693),('lzss',8293.0,30635.0,4.694079344025,-30635.0,
 0.21303431977),('lzw',8275.0,30653.0,4.704290030211,-30653.0,
 0.212571927661),('lz77',8293.0,30635.0,4.694079344025,-30635.0,
 0.21303431977),('adaptive_huffman',8975.0,29953.0,4.337381615599,-
 29953.0,0.230553842992),('elias_delta',9546.0,29382.0,4.07793840352,-
 29382.0,0.245221948212),('elias_gamma',9946.0,28982.0,3.913935250352,-
 28982.0,0.255497328401),('elias_omega',10643.0,28285.0,3.657615334022,-
 28285.0,0.273402178381),('package_merge',7692.0,31236.0,5.060842433697,-
 31236.0,0.197595561036),('golomb',7826.0,31102.0,4.974188602096,-31102.0
 ,0.201037813399),('huffman',7692.0,31236.0,5.060842433697,-31236.0,
 0.197595561036),('shannon_length',8315.0,30613.0,4.681659651233,-30613.0
 ,0.21359946568),('fixed_length',9328.0,29600.0,4.173241852487,-29600.0,
 0.239621866009),('byte_8n',9328.0,29600.0,4.173241852487,-29600.0,
 0.239621866009),('arithmetic_ideal',7653.807748555404,31274.192251444598
 ,5.086095872652,-31274.192251444598,0.196614461276),(
 'arithmetic_terminated',7655.807748555404,31272.192251444598,
 5.084767183103,-31272.192251444598,0.196665838177),(
 'adaptive_arithmetic',8040.9403058852,30887.0596941148,4.841224846739,-
 30887.0596941148,0.206559296801),('tans',7672.0,31256.0,5.074035453597,-
 31256.0,0.197081792026),('rans',7688.0,31240.0,5.063475546306,-31240.0,
 0.197492807234),('dmc',13149.898027810676,25778.101972189324,
 2.960327138482,-25778.101972189324,0.337800504208),('repair',8874.0,
 30054.0,4.386747802569,-30054.0,0.227959309494),('ctw',7904.98790008462,
 31023.01209991538,4.924485716111,-31023.01209991538,0.203066890158),(
 'ppm',7661.851575748521,31266.148424251478,5.080756213448,-
 31266.148424251478,0.196821094733),('bwt_mtf',7255.71232850214,
 31672.28767149786,5.365152067438,-31672.28767149786,0.186388006795),(
 'lz78',9553.0,29375.0,4.0749502774,-29375.0,0.245401767365)),([(1,0,
 'literal',1,1,('REQUIRED_FIELDS',12),8,8),(2,0,'literal',2,1,(
 'EXPECTED_COLORS',2),8,16),(3,0,'literal',3,1,('EVENT_FIELDS',1),8,24),(
 4,0,'literal',4,1,('FINAL_FIELDS',3),8,32),(5,0,'literal',5,1,('SEED_RE'
 ,13),8,40),(6,0,'literal',6,1,('compile',42),8,48),(7,0,'literal',7,1,(
 're',141),8,56),(8,0,'literal',8,1,('IGNORECASE',6),8,64),(9,0,'literal'
 ,9,1,('re',141),8,72),(10,0,'literal',10,1,('FINAL_KEY_RE',4),8,80)],[(
 1157,0,'literal',1157,1,('any',26),8,9256),(1158,0,'literal',1158,1,(
 'warnings',183),8,9264),(1159,0,'literal',1159,1,('report',145),8,9272),
 (1160,0,'literal',1160,1,('report',145),8,9280),(1161,0,'literal',1161,1
 ,('reports',146),8,9288),(1162,0,'literal',1162,1,('deficient',52),8,
 9296),(1163,0,'literal',1163,1,('deficient',52),8,9304),(1164,0,
 'literal',1164,1,('__name__',18),8,9312),(1165,0,'literal',1165,1,(
 'SystemExit',15),8,9320),(1166,0,'literal',1166,1,('main',116),8,9328)])
 ,((1,1,496,496.0,496.0,0.0,0.0,0.0,0.0,0.0,0.0),(2,2,496,248.0,248.0,0.0
 ,1.0,-248.0,0.5,-248.0,0.5),(4,4,496,124.0,124.0,0.0,1.0,-124.0,0.5,-
 124.0,0.5),(8,8,560,70.0,70.0,64.0,1.129032258065,-54.0,0.564516129032,-
 54.0,0.564516129032),(16,16,720,45.0,45.0,160.0,1.285714285714,-25.0,
 0.642857142857,-25.0,0.642857142857),(32,32,1120,35.0,35.0,400.0,
 1.555555555556,-10.0,0.777777777778,-10.0,0.777777777778),(64,64,2032,
 31.75,31.75,912.0,1.814285714286,-3.25,0.907142857143,-3.25,
 0.907142857143),(128,128,3616,28.25,28.25,1584.0,1.779527559055,-3.5,
 0.889763779528,-3.5,0.889763779528),(256,256,7840,30.625,30.625,4224.0,
 2.16814159292,2.375,1.08407079646,2.375,1.08407079646),(1166,1166,38928,
 33.385934819897,33.385934819897,31088.0,4.965306122449,2.760934819897,
 1.090152973711,2.760934819897,1.090152973711)))
EXPECTED_PRIMARY=33.385934819897
EXPECTED_VARIANTS=((('line_76',38752,33.234991423671,29424,9328,1166,0,0,
 -0.150943396226,0.995478832717,True),('line_72',38800,33.27615780446,
 29472,9328,1166,0,0,-0.109777015437,0.996711878339,True),('no_wrapping',
 37776,32.397941680961,28448,9328,1166,0,0,-0.987993138937,0.970406905055
 ,True),('escape_boundary_60',39008,33.454545454545,29680,9328,1166,0,0,
 0.068610634648,1.002055076038,True),('minimal_heptaquadragesary',37128,
 31.842195540309,27800,9328,1166,0,0,-1.543739279588,0.953760789149,True)
 ,('hexaquadragesary_escape',38928,33.385934819897,29600,9328,1166,0,0,
 0.0,1.0,True),('pentaquadragesary_escape',38928,33.385934819897,29600,
 9328,1166,0,0,0.0,1.0,True),('tetraquadragesary_escape',38928,
 33.385934819897,29600,9328,1166,0,0,0.0,1.0,True),(
 'triquadragesary_escape',38928,33.385934819897,29600,9328,1166,0,0,0.0,
 1.0,True),('duoquadragesary_escape',38928,33.385934819897,29600,9328,
 1166,0,0,0.0,1.0,True),('henaquadragesary_escape',38928,33.385934819897,
 29600,9328,1166,0,0,0.0,1.0,True),('quadragesary_escape',38928,
 33.385934819897,29600,9328,1166,0,0,0.0,1.0,True),(
 'enneatriacontary_escape',38928,33.385934819897,29600,9328,1166,0,0,0.0,
 1.0,True),('octatriacontary_escape',38928,33.385934819897,29600,9328,
 1166,0,0,0.0,1.0,True),('heptatriacontary_escape',38928,33.385934819897,
 29600,9328,1166,0,0,0.0,1.0,True),('hexatriacontary_escape',38928,
 33.385934819897,29600,9328,1166,0,0,0.0,1.0,True),(
 'pentatriacontary_escape',38928,33.385934819897,29600,9328,1166,0,0,0.0,
 1.0,True),('tetratriacontary_escape',38928,33.385934819897,29600,9328,
 1166,0,0,0.0,1.0,True),('tritriacontary_escape',38928,33.385934819897,
 29600,9328,1166,0,0,0.0,1.0,True),('dotriacontary_escape',38928,
 33.385934819897,29600,9328,1166,0,0,0.0,1.0,True),(
 'hentriacontary_escape',38928,33.385934819897,29600,9328,1166,0,0,0.0,
 1.0,True),('triacontary_escape',38928,33.385934819897,29600,9328,1166,0,
 0,0.0,1.0,True),('enneaicosary_escape',38928,33.385934819897,29600,9328,
 1166,0,0,0.0,1.0,True),('octaicosary_escape',38928,33.385934819897,29600
 ,9328,1166,0,0,0.0,1.0,True),('heptaicosary_escape',38928,
 33.385934819897,29600,9328,1166,0,0,0.0,1.0,True),('hexaicosary_escape',
 38928,33.385934819897,29600,9328,1166,0,0,0.0,1.0,True),(
 'pentaicosary_escape',38928,33.385934819897,29600,9328,1166,0,0,0.0,1.0,
 True),('icositetradary_escape',38928,33.385934819897,29600,9328,1166,0,0
 ,0.0,1.0,True),('icositridary_escape',38928,33.385934819897,29600,9328,
 1166,0,0,0.0,1.0,True),('icosididary_escape',38928,33.385934819897,29600
 ,9328,1166,0,0,0.0,1.0,True),('icosihenary_escape',38928,33.385934819897
 ,29600,9328,1166,0,0,0.0,1.0,True),('icosary_escape',38928,
 33.385934819897,29600,9328,1166,0,0,0.0,1.0,True),('enneadecary_escape',
 38928,33.385934819897,29600,9328,1166,0,0,0.0,1.0,True),(
 'octodecary_escape',38928,33.385934819897,29600,9328,1166,0,0,0.0,1.0,
 True),('heptadecary_escape',38928,33.385934819897,29600,9328,1166,0,0,
 0.0,1.0,True),('hexadecary_escape',38928,33.385934819897,29600,9328,1166
 ,0,0,0.0,1.0,True),('pentadecary_escape',48560,41.646655231561,39232,
 9328,1166,0,0,8.260720411664,1.247431154953,True),('tetradecary_escape',
 48560,41.646655231561,39232,9328,1166,0,0,8.260720411664,1.247431154953,
 True),('tridecary_escape',48560,41.646655231561,39232,9328,1166,0,0,
 8.260720411664,1.247431154953,True),('duodecary_escape',48560,
 41.646655231561,39232,9328,1166,0,0,8.260720411664,1.247431154953,True),
 ('undecary_escape',48560,41.646655231561,39232,9328,1166,0,0,
 8.260720411664,1.247431154953,True),('nonary_escape',48560,
 41.646655231561,39232,9328,1166,0,0,8.260720411664,1.247431154953,True),
 ('octonary_escape',48560,41.646655231561,39232,9328,1166,0,0,
 8.260720411664,1.247431154953,True),('septenary_escape',48560,
 41.646655231561,39232,9328,1166,0,0,8.260720411664,1.247431154953,True),
 ('senary_escape',58176,49.893653516295,48848,9328,1166,0,0,
 16.507718696398,1.494451294698,True),('quinary_escape',58176,
 49.893653516295,48848,9328,1166,0,0,16.507718696398,1.494451294698,True)
 ,('quaternary_escape',58176,49.893653516295,48848,9328,1166,0,0,
 16.507718696398,1.494451294698,True),('ternary_escape',77408,
 66.387650085763,68080,9328,1166,0,0,33.001715265866,1.988491574188,True)
 ,('decimal_escape',48560,41.646655231561,39232,9328,1166,0,0,
 8.260720411664,1.247431154953,True),('decimal_entity',58176,
 49.893653516295,48848,9328,1166,0,0,16.507718696398,1.494451294698,True)
 ,('binary_escape',96656,82.895368782161,87328,9328,1166,0,0,
 49.509433962264,2.482942868886,True),('hex_escape',38928,33.385934819897
 ,29600,9328,1166,0,0,0.0,1.0,True),('octal_escape',38928,33.385934819897
 ,29600,9328,1166,0,0,0.0,1.0,True),('shell_escape',87024,74.634648370497
 ,77696,9328,1166,0,0,41.2487135506,2.235511713933,True),('regex_escape',
 67792,58.140651801029,58464,9328,1166,0,0,24.754716981132,1.741471434443
 ,True),('js_escape',67792,58.140651801029,58464,9328,1166,0,0,
 24.754716981132,1.741471434443,True),('css_escape',67792,58.140651801029
 ,58464,9328,1166,0,0,24.754716981132,1.741471434443,True),('html_entity'
 ,67792,58.140651801029,58464,9328,1166,0,0,24.754716981132,
 1.741471434443,True),('chr_printable',23840,20.445969125214,14512,9328,
 1166,0,0,-12.939965694683,0.612412659268,True),('checksum_double_sha256'
 ,39072,33.509433962264,29744,9328,1166,0,0,0.123499142367,1.003699136868
 ,True),('lf',38328,32.871355060034,29000,9328,1166,0,0,-0.514579759863,
 0.984586929716,True),('longer_label',39008,33.454545454545,29680,9328,
 1166,0,0,0.068610634648,1.002055076038,True),('no_header_footer',38480,
 33.001715265866,29152,9328,1166,0,0,-0.384219554031,0.988491574188,True)
 ,('header_footer_excluded',38480,33.001715265866,29152,9328,1166,0,0,-
 0.384219554031,0.988491574188,True),('crlfs_excluded',37728,
 32.356775300172,28400,9328,1166,0,0,-1.029159519726,0.969173859433,True)
 ,('container_excluded',9328,8.0,0,9328,1166,0,0,-25.385934819897,
 0.239621866009,True),('data_8bit',38928,33.385934819897,29600,9328,1166,
 0,0,0.0,1.0,True),('data_utf8_newline',260496,223.409948542024,197456,
 63040,1166,0,0,190.024013722127,6.691738594328,True),('data_dictionary',
 86816,74.456260720412,77488,9328,1166,0,0,41.070325900515,2.230168516235
 ,True),('reversed',38928,33.385934819897,29600,9328,1166,0,0,0.0,1.0,
 True),('hapax_merged',38928,33.385934819897,29600,9328,1166,0,0,0.0,1.0,
 True),('hapax_removed',37520,33.410507569012,28536,8984,1123,0,0,
 0.024572749114,1.000736020999,True),('dis_merged',38928,33.385934819897,
 29600,9328,1166,0,0,0.0,1.0,True),('cap_2_overflow',38928,
 33.385934819897,29600,9328,1166,0,0,0.0,1.0,True),('cap_3_overflow',
 38928,33.385934819897,29600,9328,1166,0,0,0.0,1.0,True),(
 'cap_5_overflow',38928,33.385934819897,29600,9328,1166,0,0,0.0,1.0,True)
 ),(('first_half',17312,29.694682675815,13231,4081,583,0,0,-
 3.691252144082,0.889436909166,True),('second_half',19696,33.783876500858
 ,15032,4664,583,0,0,0.397941680961,1.011919441019,True),(
 'even_positions',19696,33.783876500858,15032,4664,583,0,0,0.397941680961
 ,1.011919441019,True),('odd_positions',19696,33.783876500858,15032,4664,
 583,0,0,0.397941680961,1.011919441019,True)),(('drop_one_hapax_type',
 38896,33.387124463519,29576,9320,1165,0,0,0.001189643622,1.000035633078,
 True),('duplicate_hapax',40352,33.376344086022,30680,9672,1209,0,0,-
 0.009590733876,0.999712731307,True)))
EXPECTED_ENTROPY_COMP=[('heptaquadragesary',33.385934819897,
 26.821777231085,5.086095872652,0.0,1.0,527.607358693267,0.0),(
 'hexaquadragesary',33.385934819897,26.821777231085,5.086095872652,0.0,
 1.0,527.607358693267,0.0),('pentaquadragesary',33.385934819897,
 26.821777231085,5.086095872652,0.0,1.0,527.607358693267,0.0),(
 'tetraquadragesary',33.385934819897,26.821777231085,5.086095872652,0.0,
 1.0,527.607358693267,0.0),('triquadragesary',33.385934819897,
 26.821777231085,5.086095872652,0.0,1.0,527.607358693267,0.0),(
 'duoquadragesary',33.385934819897,26.821777231085,5.086095872652,0.0,1.0
 ,527.607358693267,0.0),('henaquadragesary',33.385934819897,
 26.821777231085,5.086095872652,0.0,1.0,527.607358693267,0.0),(
 'quadragesary',33.385934819897,26.821777231085,5.086095872652,0.0,1.0,
 527.607358693267,0.0),('enneatriacontary',33.385934819897,
 26.821777231085,5.086095872652,0.0,1.0,527.607358693267,0.0),(
 'octatriacontary',33.385934819897,26.821777231085,5.086095872652,0.0,1.0
 ,527.607358693267,0.0),('heptatriacontary',33.385934819897,
 26.821777231085,5.086095872652,0.0,1.0,527.607358693267,0.0),(
 'hexatriacontary',33.385934819897,26.821777231085,5.086095872652,0.0,1.0
 ,527.607358693267,0.0),('pentatriacontary',33.385934819897,
 26.821777231085,5.086095872652,0.0,1.0,527.607358693267,0.0),(
 'tetratriacontary',33.385934819897,26.821777231085,5.086095872652,0.0,
 1.0,527.607358693267,0.0),('tritriacontary',33.385934819897,
 26.821777231085,5.086095872652,0.0,1.0,527.607358693267,0.0),(
 'dotriacontary',33.385934819897,26.821777231085,5.086095872652,0.0,1.0,
 527.607358693267,0.0),('hentriacontary',33.385934819897,26.821777231085,
 5.086095872652,0.0,1.0,527.607358693267,0.0),('triacontary',
 33.385934819897,26.821777231085,5.086095872652,0.0,1.0,527.607358693267,
 0.0),('enneaicosary',33.385934819897,26.821777231085,5.086095872652,0.0,
 1.0,527.607358693267,0.0),('octaicosary',33.385934819897,26.821777231085
 ,5.086095872652,0.0,1.0,527.607358693267,0.0),('heptaicosary',
 33.385934819897,26.821777231085,5.086095872652,0.0,1.0,527.607358693267,
 0.0),('hexaicosary',33.385934819897,26.821777231085,5.086095872652,0.0,
 1.0,527.607358693267,0.0),('pentaicosary',33.385934819897,
 26.821777231085,5.086095872652,0.0,1.0,527.607358693267,0.0),(
 'icositetradary',33.385934819897,26.821777231085,5.086095872652,0.0,1.0,
 527.607358693267,0.0),('icositridary',33.385934819897,26.821777231085,
 5.086095872652,0.0,1.0,527.607358693267,0.0),('icosididary',
 33.385934819897,26.821777231085,5.086095872652,0.0,1.0,527.607358693267,
 0.0),('icosihenary',33.385934819897,26.821777231085,5.086095872652,0.0,
 1.0,527.607358693267,0.0),('icosary',33.385934819897,26.821777231085,
 5.086095872652,0.0,1.0,527.607358693267,0.0),('enneadecary',
 33.385934819897,26.821777231085,5.086095872652,0.0,1.0,527.607358693267,
 0.0),('octodecary',33.385934819897,26.821777231085,5.086095872652,0.0,
 1.0,527.607358693267,0.0),('heptadecary',33.385934819897,26.821777231085
 ,5.086095872652,0.0,1.0,527.607358693267,0.0),('hexadecary',
 33.385934819897,26.821777231085,5.086095872652,0.0,1.0,527.607358693267,
 0.0),('pentadecary',41.646655231561,35.082497642748,6.344554448623,
 8.260720411664,1.247431154953,690.102813030663,162.495454337396),(
 'tetradecary',41.646655231561,35.082497642748,6.344554448623,
 8.260720411664,1.247431154953,690.102813030663,162.495454337396),(
 'tridecary',41.646655231561,35.082497642748,6.344554448623,
 8.260720411664,1.247431154953,690.102813030663,162.495454337396),(
 'duodecary',41.646655231561,35.082497642748,6.344554448623,
 8.260720411664,1.247431154953,690.102813030663,162.495454337396),(
 'undecary',41.646655231561,35.082497642748,6.344554448623,8.260720411664
 ,1.247431154953,690.102813030663,162.495454337396),('nonary',
 41.646655231561,35.082497642748,6.344554448623,8.260720411664,
 1.247431154953,690.102813030663,162.495454337396),('octonary',
 41.646655231561,35.082497642748,6.344554448623,8.260720411664,
 1.247431154953,690.102813030663,162.495454337396),('septenary',
 41.646655231561,35.082497642748,6.344554448623,8.260720411664,
 1.247431154953,690.102813030663,162.495454337396),('senary',
 49.893653516295,43.329495927482,7.600922561843,16.507718696398,
 1.494451294698,852.328341364176,324.720982670909),('quinary',
 49.893653516295,43.329495927482,7.600922561843,16.507718696398,
 1.494451294698,852.328341364176,324.720982670909),('quaternary',
 49.893653516295,43.329495927482,7.600922561843,16.507718696398,
 1.494451294698,852.328341364176,324.720982670909),('ternary',
 66.387650085763,59.823492496951,10.113658788282,33.001715265866,
 1.988491574188,1176.779398031202,649.172039337935),('decimal',
 41.646655231561,35.082497642748,6.344554448623,8.260720411664,
 1.247431154953,690.102813030663,162.495454337396),('binary',
 82.895368782161,76.331211193349,12.628485477473,49.509433962264,
 2.482942868886,1501.500380702111,973.893022008844),('hex',
 33.385934819897,26.821777231085,5.086095872652,0.0,1.0,527.607358693267,
 0.0),('octal',33.385934819897,26.821777231085,5.086095872652,0.0,1.0,
 527.607358693267,0.0),('shell',74.634648370497,68.070490781685,
 11.370026901502,41.2487135506,2.235511713933,1339.004926364715,
 811.397567671448),('regex',58.140651801029,51.576494212217,
 8.857290675062,24.754716981132,1.741471434443,1014.553869697689,
 486.946511004422),('js',58.140651801029,51.576494212217,8.857290675062,
 24.754716981132,1.741471434443,1014.553869697689,486.946511004422),(
 'css',58.140651801029,51.576494212217,8.857290675062,24.754716981132,
 1.741471434443,1014.553869697689,486.946511004422),('hent',
 58.140651801029,51.576494212217,8.857290675062,24.754716981132,
 1.741471434443,1014.553869697689,486.946511004422),('uesc',
 49.893653516295,43.329495927482,7.600922561843,16.507718696398,
 1.494451294698,852.328341364176,324.720982670909),('utf7',
 22.408233276158,15.844075687345,3.413725672027,-10.977701543739,
 0.67118783395,311.666555587094,-215.940803106174),('puny',
 11.862778730703,5.298621141891,1.807205048051,-21.523156089194,
 0.355322646938,104.228421603225,-423.378937090042),('pct',
 19.842195540309,13.278037951496,3.02280913763,-13.543739279588,
 0.594327990136,261.190392861025,-266.416965832242),('qp',16.686106346484
 ,10.121948757671,2.542002704951,-16.699828473413,0.499794492396,
 199.107411968001,-328.499946725267),('base91',10.545454545455,
 3.981296956642,1.606520623976,-22.840480274443,0.315865187012,
 78.315525230485,-449.291833462783),('z85',10.716981132075,4.152823543263
 ,1.632651408361,-22.668953687822,0.321002877106,81.689600279019,-
 445.917758414249),('base45',12.768439108062,6.204281519249,
 1.945175589602,-20.617495711835,0.382449650637,122.043537859485,-
 405.563820833783),('base62',11.471698113208,4.907540524395,
 1.747626859654,-21.91423670669,0.343608713522,96.535530492568,-
 431.071828200699),('base58',11.650085763293,5.085928174481,
 1.774802875414,-21.735849056604,0.348951911221,100.044568543043,-
 427.562790150224),('base85',10.703259005146,4.139101416333,1.63056094561
 ,-22.682675814751,0.320591861899,81.419674275136,-446.187684418131),(
 'base16',16.891938250429,10.327780661616,2.573359646212,-16.493996569468
 ,0.50595972051,203.156302026241,-324.451056667026),('base32',
 13.639794168096,7.075636579284,2.077919974277,-19.746140651801,
 0.408549116317,139.183839106037,-388.42351958723),('base64',
 11.403087478559,4.838929889747,1.7371745459,-21.982847341338,
 0.341553637485,95.185900473154,-432.421458220113),('yenc',8.699828473413
 ,2.135670884601,1.325353383996,-24.686106346484,0.260583641595,
 42.010477708259,-485.596880985008),('xxe',11.252144082333,4.68798649352,
 1.714179455641,-22.133790737564,0.337032470201,92.216714430445,-
 435.390644262823),('uue',11.252144082333,4.68798649352,1.714179455641,-
 22.133790737564,0.337032470201,92.216714430445,-435.390644262823),('hqx'
 ,11.57461406518,5.010456476368,1.763305330284,-21.811320754717,
 0.346691327579,98.559975521688,-429.047383171579),('hog',8.164665523156,
 1.600507934344,1.243825336715,-25.221269296741,0.2445540485,
 31.483363556833,-496.123995136434),('grp',8.219554030875,1.655396442062,
 1.252187187718,-25.166380789022,0.24619810933,32.563067572364,-
 495.044291120903),('wad',8.192109777015,1.627952188203,1.248006262217,-
 25.193825042882,0.245376078915,32.023215564599,-495.584143128669),('pak'
 ,8.521440823328,1.957283234515,1.298177368235,-24.864493996569,
 0.255240443896,38.501439657784,-489.105919035484),('zoo',8.617495711835,
 2.053338123023,1.312810607491,-24.768439108062,0.258117550349,
 40.390921684963,-487.216437008305),('arc',8.21269296741,1.648535378597,
 1.251141956343,-25.173241852487,0.245992601726,32.428104570423,-
 495.179254122845),('lha',8.267581475129,1.703423886316,1.259503807346,-
 25.118353344768,0.247636662557,33.507808585954,-494.099550107314),('arj'
 ,8.782161234991,2.218003646179,1.3378961605,-24.603773584906,
 0.26304973284,43.630033731555,-483.977324961712),('cab',8.548885077187,
 1.984727488374,1.302358293737,-24.83704974271,0.256062474312,
 39.041291665549,-488.566067027718),('rar',8.349914236707,1.785756647894,
 1.272046583851,-25.03602058319,0.250102753802,35.12736460925,-
 492.479994084018),('ar',8.466552315609,1.902394726796,1.289815517232,-
 24.919382504288,0.253596383066,37.421735642253,-490.185623051014),(
 'cpio',10.53859348199,3.974435893177,1.6054753926,-22.847341337907,
 0.315659679408,78.180562228543,-449.426796464724),('tar',70.257289879931
 ,63.693132291119,10.703169284003,36.871355060034,2.104397862721,
 1252.898531126129,725.291172432861),('7z',8.699828473413,2.135670884601,
 1.325353383996,-24.686106346484,0.260583641595,42.010477708259,-
 485.596880985008),('zip',7.3756432247,0.811485635887,1.123623728545,-
 26.010291595197,0.220920674065,15.962618333577,-511.64474035969),('zlib'
 ,6.593481989708,0.029324400896,1.004467351751,-26.792452830189,
 0.197492807234,0.576836112262,-527.030522581005),('gzip',6.675814751286,
 0.111657162474,1.017010128255,-26.710120068611,0.199958898479,
 2.196392135558,-525.410966557709),('xz',8.397941680961,1.833784092148,
 1.279363203478,-24.987993138937,0.251541307028,36.072105622839,-
 491.535253070428),('bzip2',7.148370497427,0.584212908615,1.089000439235,
 -26.23756432247,0.21411323469,11.491968894269,-516.115389798998),('lzx',
 6.572898799314,0.008741210501,1.001331657624,-26.813036020583,
 0.196876284423,0.171947106438,-527.435411586829),('lznt1',7.684391080617
 ,1.120233491805,1.170659140438,-25.70154373928,0.230168516235,
 22.035953420938,-505.571405272329),('lzrw',7.670668953688,1.106511364875
 ,1.168568677687,-25.715265866209,0.229757501028,21.766027417055,-
 505.841331276212),('lzjb',7.684391080617,1.120233491805,1.170659140438,-
 25.70154373928,0.230168516235,22.035953420938,-505.571405272329),('lzf',
 7.430531732419,0.866374143606,1.131985579548,-25.955403087479,
 0.222564734895,17.042322349108,-510.56503634416),('lzma',8.80102915952,
 2.236871570707,1.340770546783,-24.584905660377,0.263614878751,
 44.001181986894,-483.606176706373),('lzo',7.464837049743,0.90067946093,
 1.137211736425,-25.921097770154,0.223592272914,17.717137358815,-
 509.890221334453),('snappy',7.416809605489,0.852652016676,1.129895116798
 ,-25.969125214408,0.222153719688,16.772396345225,-510.834962348042),(
 'lz4',7.650085763293,1.085928174481,1.165432983561,-25.735849056604,
 0.229140978216,21.361138411231,-506.246220282036),('zstd',7.192967409949
 ,0.628809821136,1.095794443175,-26.192967409949,0.215449034114,
 12.369228406888,-515.238130286379),('brotli',9.047169811321,
 2.483012222508,1.378268222375,-24.338765008576,0.270987464036,
 48.84297968154,-478.764379011727),('deflate',6.67667238422,
 0.112514795407,1.017140782177,-26.709262435678,0.19998458693,
 2.213262510801,-525.394096182466),('lzss',7.112349914237,0.548192325424,
 1.083512974515,-26.27358490566,0.21303431977,10.783413134077,-
 516.82394555919),('lzw',7.096912521441,0.532754932628,1.08116120392,-
 26.289022298456,0.212571927661,10.479746379709,-517.127612313558),(
 'lz77',7.112349914237,0.548192325424,1.083512974515,-26.27358490566,
 0.21303431977,10.783413134077,-516.82394555919),('adaptive_huffman',
 7.697255574614,1.133097985802,1.172618949267,-25.688679245283,
 0.230553842992,22.289009049578,-505.318349643689),('elias_delta',
 8.186963979417,1.622806390604,1.247222338685,-25.19897084048,
 0.245221948212,31.921993313143,-495.685365380125),('elias_gamma',
 8.530017152659,1.965859563846,1.299483907455,-24.855917667238,
 0.255497328401,38.670143410211,-488.937215283057),('elias_omega',
 9.127787307033,2.56362971822,1.390549691036,-24.258147512864,
 0.273402178381,50.428794954351,-477.178563738916),('package_merge',
 6.596912521441,0.032754932628,1.004989967438,-26.789022298456,
 0.197595561036,0.644317613233,-526.963041080035),('package_merge_l',10.0
 ,3.435842411187,1.523424729632,-23.385934819897,0.299527332511,
 67.585966576147,-460.021392117121),('golomb',6.711835334477,
 0.147677745664,1.022497592976,-26.67409948542,0.201037813399,
 2.90494789575,-524.702410797517),('golomb_m',26.0,19.435842411187,
 3.960904297044,-7.385934819897,0.778771064529,382.319687103395,-
 145.287671589872),('tans',6.579759862779,0.015602273966,1.002376889,-
 26.806174957118,0.197081792026,0.306910108379,-527.300448584888),(
 'tans_e',7660.0,7653.435842411188,1166.94334289828,7626.614065180103,
 229.437936703658,150549.64609366673,150022.03873497347),('rans',
 6.593481989708,0.029324400896,1.004467351751,-26.792452830189,
 0.197492807234,0.576836112262,-527.030522581005),('rans_e',957.0,
 950.435842411187,145.791746625803,923.614065180103,28.664765721332,
 18695.88805028265,18168.280691589385),('dmc',11.277785615618,
 4.713628026806,1.718085750232,-22.108149204279,0.337800504208,
 92.721105378626,-434.886253314641),('dmc_states',71.0,64.435842411187,
 10.816315580389,37.614065180103,2.12664406083,1267.508276086281,
 739.900917393013),('repair',7.61063464837,1.046477059558,1.159422903152,
 -25.775300171527,0.227959309494,20.585101150068,-507.022257543199),(
 'repair_g_over_n',0.845626072041,-5.718531516771,0.128824767017,-
 32.540308747856,0.025328812166,-112.488418764111,-640.095777457379),(
 'ctw',6.779577958906,0.215420370094,1.032817671907,-26.606356860991,
 0.203066890158,4.237503409809,-523.369855283459),('ppm',6.571056239922,
 0.006898651109,1.00105095757,-26.814878579976,0.196821094733,
 0.135702383135,-527.471656310132),('ppm_escapes_per_token',1.6243567753,
 -4.939800813512,0.247458528124,-31.761578044597,0.048653925195,-
 97.170118043767,-624.777476737034),('bwt_mtf',6.222737846057,-
 0.341419742756,0.94798727207,-27.16319697384,0.186388006795,-
 6.716019118687,-534.323377811954),('bwt_run_count_share',0.815766923736,
 -5.748390665076,0.124275950524,-32.570167896161,0.024434449062,-
 113.075773816476,-640.683132509743),('lz78',8.192967409949,
 1.628809821136,1.248136916139,-25.192967409949,0.245401767365,
 32.040085939841,-495.567272753426),('lz78_normalized_complexity',
 5.137361079796,-1.426796509017,0.782638291401,-28.248573740101,
 0.153878006038,-28.066310857383,-555.67366955065),('huffman',
 6.596912521441,0.032754932628,1.004989967438,-26.789022298456,
 0.197595561036,0.644317613233,-526.963041080035),('shannon_length',
 7.131217838765,0.567060249952,1.086387360797,-26.254716981132,
 0.21359946568,11.154561389416,-516.452797303851),('fixed_length',8.0,
 1.435842411187,1.218739783706,-25.385934819897,0.239621866009,
 28.244251510241,-499.363107183027),('arithmetic_ideal',6.564157588813,
 0.0,1.0,-26.821777231085,0.196614461276,0.0,-527.607358693267),(
 'arithmetic_terminated',6.565872854679,0.001715265866,1.000261307844,-
 26.820061965218,0.196665838177,0.033740750485,-527.573617942782),(
 'adaptive_arithmetic_alpha_0p5',6.896175219456,0.332017630643,
 1.05058038692,-26.489759600442,0.206559296801,6.531071510808,-
 521.076287182459),('simple_good_turing',6.273897569108,-0.290260019705,
 0.955781070796,-27.11203725079,0.187920380332,-5.709663495129,-
 533.317022188397),('simple_good_turing_full',6.649588940589,
 0.085431351777,1.013014823398,-26.736345879308,0.199173363767,
 1.680507949646,-525.926850743621),('stupid_backoff',6.658887980375,
 0.094730391562,1.014431462115,-26.727046839522,0.199451895425,
 1.86342803646,-525.743930656807),('katz_backoff',6.697028112324,
 0.132870523511,1.020241824136,-26.688906707573,0.200594296624,
 2.613677138318,-524.993681554949),('jelinek_mercer',6.737508062323,
 0.17335047351,1.026408639824,-26.648426757574,0.201806781768,
 3.409952467689,-524.197406225578),('kneser_ney',6.564157588813,0.0,1.0,-
 26.821777231085,0.196614461276,0.0,-527.607358693267),(
 'modified_kneser_ney',6.660701956488,0.096544367675,1.014707807722,-
 26.725232863409,0.199506228968,1.89911050215,-525.708248191118),(
 'witten_bell',6.381081154928,-0.183076433884,0.972109683321,-
 27.004853664969,0.191130821687,-3.601270448581,-531.208629141848),(
 'witten_bell_full',6.745268695671,0.181111106858,1.0275909139,-
 26.640666124226,0.202039233949,3.562610780642,-524.044747912626),(
 'perks',6.4599479282,-0.104209660613,0.984124442596,-26.925986891697,
 0.19349309711,-2.049893387474,-529.657252080741),('laplace',
 6.702402000688,0.138244411876,1.021060495579,-26.683532819209,
 0.200755259268,2.719386130737,-524.88797256253),('jeffreys',
 6.593900176878,0.029742588066,1.004531059418,-26.792034643019,
 0.197505333083,0.585062212501,-527.022296480766),('wolpert_wolf',
 6.467172622928,-0.096984965884,0.985225070457,-26.918762196969,
 0.193709496464,-1.907777446746,-529.515136140013),('nsb',6.702402292727,
 0.138244703914,1.021060540068,-26.68353252717,0.200755268016,
 2.719391875384,-524.887966817883),('miller_madow',6.677989444526,
 0.113831855713,1.017341426401,-26.707945375371,0.200024036486,
 2.239170216449,-525.368188476818),('panzeri_treves',6.686346199709,
 0.122188610897,1.018614515152,-26.699588620188,0.200274344145,
 2.403554757097,-525.20380393617),('grassberger',6.920293914085,
 0.356136325272,1.054254688504,-26.465640905812,0.207281717628,
 7.00550691674,-520.601851776527),('hausser_strimmer',6.66889365432,
 0.104736065507,1.015955751228,-26.717041165577,0.199751592708,
 2.060248223153,-525.547110470114),('chao_shen',6.740601351485,
 0.176443762672,1.026879879144,-26.645333468413,0.201899434233,
 3.470800118099,-524.136558575168),('basharin_sd',0.050836624602,-
 6.513320964211,0.007744577109,-33.335098195295,0.001522695856,-
 128.122608753384,-655.729967446651),('jackknife_entropy',6.714432166989,
 0.150274578176,1.022893200863,-26.671502652909,0.201115595631,
 2.956029818124,-524.651328875143),('simpson',0.019694665023,-
 6.54446292379,0.003000333974,-33.366240154874,0.000589909048,-
 128.735197803557,-656.342556496824),('gini_simpson',0.980305334977,-
 5.583852253836,0.149342138989,-32.40562948492,0.029362824203,-
 109.839162170257,-637.446520863524),('renyi_2',5.666051310714,-
 0.898106278098,0.863180268611,-27.719883509183,0.169713723497,-
 17.666520645918,-545.273879339185),('berger_parker',0.089193825043,-
 6.47496376377,0.01358800788,-33.296740994854,0.002671598849,-
 127.368089728146,-654.975448421413)]
EXPECTED_RICHNESS_COMP=[('chao1',209.986486486486,115.360955290624,
 2.219131389095,-11224520719.426205,1.8708e-08),('chao1_bc',
 208.763157894737,114.137626698875,2.206203286327,-11224520720.649532,
 1.8599e-08),('zelterman',225.307418875468,130.681887679605,
 2.381042579398,-11224520704.105272,2.0073e-08),('chao_bunge10',
 220.115755778374,125.490224582512,2.326177227188,-11224520709.296936,
 1.961e-08),('chao_lee',309.119669307007,214.494138111145,3.266768126957,
 -11224520620.293022,2.754e-08),('efron_thisted10',203.0,108.374468804138
 ,2.145298392881,-11224520726.412691,1.8085e-08),('good_toulmin10',203.0,
 108.374468804138,2.145298392881,-11224520726.412691,1.8085e-08),(
 'jackknife1',227.963121783876,133.337590588014,2.40910797438,-
 11224520701.44957,2.0309e-08),('jackknife2',233.984535369077,
 139.359004173214,2.472742106829,-11224520695.428156,2.0846e-08),(
 'bootstrap',207.461080910633,112.835549714771,2.192442972724,-
 11224520721.95161,1.8483e-08),('good_turing_v_over_c',192.083704363313,
 97.45817316745,2.029935282115,-11224520737.328987,1.7113e-08),(
 'margalef',26.057397998632,-68.568133197231,0.275373862311,-
 11224520903.355293,2.321e-09),('menhinick',5.417793567081,-
 89.207737628781,0.057255092771,-11224520923.994898,4.83e-10),('ttr',
 0.158662092624,-94.466869103238,0.001676736612,-11224520929.254028,
 1.4e-11)]
EXPECTED_SHARES=((0.232432432432,0.2,0.767567567568,0.036878216123,
 0.06346483705))
EXPECTED_SPECTRUM=[(1,43,0.232432432432,0.036878216123,0.232432432432,
 0.036878216123,0.057233752602,0.057233752602,0.036878216123,
 0.036878216123,33.385934819897,644.279069767442),(2,37,0.2,0.06346483705
 ,0.432432432432,0.100343053173,0.088826904954,0.146060657556,
 0.06346483705,0.100343053173,33.385934819897,482.081081081081),(3,25,
 0.135135135135,0.064322469983,0.567567567568,0.164665523156,
 0.084295195167,0.230355852724,0.064322469983,0.164665523156,
 33.385934819897,581.12),(4,17,0.091891891892,0.058319039451,
 0.659459459459,0.222984562607,0.07274025678,0.303096109504,
 0.058319039451,0.222984562607,33.385934819897,498.647058823529),(5,11,
 0.059459459459,0.047169811321,0.718918918919,0.270154373928,
 0.05652066697,0.359616776474,0.047169811321,0.270154373928,
 33.385934819897,487.818181818182),(6,9,0.048648648649,0.046312178388,
 0.767567567568,0.316466552316,0.053637228736,0.41325400521,
 0.046312178388,0.316466552316,33.385934819897,393.888888888889),(7,5,
 0.027027027027,0.030017152659,0.794594594595,0.346483704974,
 0.033747895005,0.447001900216,0.030017152659,0.346483704974,
 33.385934819897,123.6),(8,3,0.016216216216,0.020583190395,0.810810810811
 ,0.367066895369,0.022537337679,0.469539237894,0.020583190395,
 0.367066895369,33.385934819897,595.333333333333),(9,2,0.010810810811,
 0.015437392796,0.821621621622,0.382504288165,0.016503378637,
 0.486042616532,0.015437392796,0.382504288165,33.385934819897,533.0),(10,
 2,0.010810810811,0.017152658662,0.832432432432,0.399656946827,
 0.017939891369,0.5039825079,0.017152658662,0.399656946827,
 33.385934819897,40.0),('gt10',31,0.167567567568,0.600343053173,1.0,1.0,
 0.4960174921,1.0,0.600343053173,1.0,33.385934819897,221.354838709677)]
EXPECTED_ELIGIBLE=(105,(0.007545723185,0.005968711541,0.002954068992,
 0.045326950348),(0.001189643622,0.001189643622,0.001189643622,
 0.001189643622),[(0,[]),(0,[]),(0,[]),(83,['FileReport','OSError',
 'Optional','Path','REQUIRED_FIELDS','Sequence','__name__','add',
 'add_argument','aggregate','args','argv','bool','by_seed','correct',
 'counts','cube','cubes','default_factory','deficient','digest',
 'directory','duplicate_of','entry','errors','event','event_colors','exc'
 ,'expected_color','field','filename_seed','final','final_entries',
 'found','glob','group','headers','help','i','in_box','inputs','is_file',
 'is_number','isinstance','item','items','join','json','key','key_color',
 'label','line','lines','match','matches','message','object','parser',
 'path','paths','pos','print','re','reports','resolved','row','rows',
 'seen','seen_cubes','seen_final','set','status','sum','total_counted',
 'type','unique','valid','value','verified','verified_percent','warn',
 'warnings','widths']),(22,['EXPECTED_COLORS','append','color',
 'cube_index','data','dict','error','events','float','fmt','get','int',
 'is_int','len','list','name','r','report','seed','sorted','str',
 'summary']),(0,[])],[('report',104,3.486912355059,3472.137221269297,
 0.045326950348,0.001189643622),('error',44,4.727920454563,
 1468.981132075472,0.025829885985,0.001189643622),('name',36,
 5.017427071758,1201.893653516295,0.015835091607,0.001189643622),('r',32,
 5.1873520732,1068.349914236707,0.010890576928,0.001189643622),('cubes',
 30,5.280461477592,1001.578044596913,0.008431377286,0.001189643622),(
 'path',30,5.280461477592,1001.578044596913,0.008431377286,0.001189643622
 ),('value',30,5.280461477592,1001.578044596913,0.008431377286,
 0.001189643622),('data',26,5.486912355059,868.034305317324,
 0.017573952033,0.001189643622),('color',23,5.663790117143,
 767.876500857633,0.013890201975,0.001189643622),('get',23,5.663790117143
 ,767.876500857633,0.013890201975,0.001189643622)],[('OSError',3,
 8.602389572479,100.157804459691,0.003575068323,0.001189643622),(
 'REQUIRED_FIELDS',3,8.602389572479,100.157804459691,0.003575068323,
 0.001189643622),('add_argument',3,8.602389572479,100.157804459691,
 0.003575068323,0.001189643622),('aggregate',3,8.602389572479,
 100.157804459691,0.003575068323,0.001189643622),('argv',3,8.602389572479
 ,100.157804459691,0.003575068323,0.001189643622),('by_seed',3,
 8.602389572479,100.157804459691,0.003575068323,0.001189643622),(
 'default_factory',3,8.602389572479,100.157804459691,0.003575068323,
 0.001189643622),('deficient',3,8.602389572479,100.157804459691,
 0.003575068323,0.001189643622),('directory',3,8.602389572479,
 100.157804459691,0.003575068323,0.001189643622),('field',3,
 8.602389572479,100.157804459691,0.003575068323,0.001189643622)],[(
 'EXPECTED_COLORS',9,0.007718696398,7.017427071758,0.037544586712,
 0.008251689319,9,0,300.473413379074,0.007718696398,6.563697549599,
 33.387124463519,-0.000460039214,0.999929916489,0.001189643622,
 1.000035633078,6.549452800116,33.396715643907,-0.014704788697,
 0.997759836126,0.01078082401,1.000322915146),('FileReport',7,
 0.006003430532,7.379997151143,0.030710093932,0.006749579001,7,0,
 233.70154373928,0.006003430532,6.563364832377,33.387124463519,-
 0.000792756435,0.999879229524,0.001189643622,1.000035633078,
 6.550542949072,33.39430543572,-0.01361463974,0.997925912113,
 0.008370615823,1.000250722823),('OSError',3,0.002572898799,
 8.602389572479,0.015341480476,0.003371807807,3,0,100.157804459691,
 0.002572898799,6.562174427272,33.387124463519,-0.001983161541,
 0.999697880267,0.001189643622,1.000035633078,6.555183204952,
 33.38950988822,-0.008974383861,0.998632820169,0.003575068323,
 1.000107083068),('Optional',15,0.012864493997,6.280461477592,
 0.056002798016,0.012308503853,15,0,500.789022298456,0.012864493997,
 6.564359407979,33.387124463519,0.000201819166,1.000030745631,
 0.001189643622,1.000035633078,6.549174802874,33.39009556907,-
 0.014982785939,0.997717485338,0.004160749173,1.00012462581),('Path',17,
 0.014579759863,6.09988923195,0.061644989184,0.013548565675,17,0,
 567.560891938251,0.014579759863,6.564519475168,33.387124463519,
 0.000361886356,1.000055130662,0.001189643622,1.000035633078,
 6.549837668812,33.392515230635,-0.01431992,0.997818467975,0.006580410738
 ,1.000197101288),('REQUIRED_FIELDS',3,0.002572898799,8.602389572479,
 0.015341480476,0.003371807807,3,0,100.157804459691,0.002572898799,
 6.562174427272,33.387124463519,-0.001983161541,0.999697880267,
 0.001189643622,1.000035633078,6.555183204952,33.38950988822,-
 0.008974383861,0.998632820169,0.003575068323,1.000107083068),('Sequence'
 ,4,0.003430531732,8.1873520732,0.019468404823,0.004278838634,4,0,
 133.543739279588,0.003430531732,6.56259522126,33.387124463519,-
 0.001562367553,0.999761985063,0.001189643622,1.000035633078,
 6.55361228043,33.390705679862,-0.010545308383,0.998393501643,
 0.004770859965,1.000142900296),('__name__',7,0.006003430532,
 7.379997151143,0.030710093932,0.006749579001,7,0,233.70154373928,
 0.006003430532,6.563364832377,33.387124463519,-0.000792756435,
 0.999879229524,0.001189643622,1.000035633078,6.550542949072,
 33.39430543572,-0.01361463974,0.997925912113,0.008370615823,
 1.000250722823),('add',8,0.006861063465,7.1873520732,0.034181082849,
 0.007512445893,8,0,267.087478559177,0.006861063465,6.563542348339,
 33.387124463519,-0.000615240473,0.999906272745,0.001189643622,
 1.000035633078,6.549919737647,33.395509499136,-0.014237851166,
 0.997830970544,0.009574679239,1.000286787813),('add_argument',3,
 0.002572898799,8.602389572479,0.015341480476,0.003371807807,3,0,
 100.157804459691,0.002572898799,6.562174427272,33.387124463519,-
 0.001983161541,0.999697880267,0.001189643622,1.000035633078,
 6.555183204952,33.38950988822,-0.008974383861,0.998632820169,
 0.003575068323,1.000107083068),('aggregate',3,0.002572898799,
 8.602389572479,0.015341480476,0.003371807807,3,0,100.157804459691,
 0.002572898799,6.562174427272,33.387124463519,-0.001983161541,
 0.999697880267,0.001189643622,1.000035633078,6.555183204952,
 33.38950988822,-0.008974383861,0.998632820169,0.003575068323,
 1.000107083068),('append',11,0.009433962264,6.727920454563,
 0.043994708435,0.009669321132,11,0,367.245283018868,0.009433962264,
 6.563959473928,33.387124463519,-0.000198114885,0.999969818689,
 0.001189643622,1.000035633078,6.548923005575,33.399134199134,-
 0.015234583238,0.997679125915,0.013199379237,1.000395357485),('args',4,
 0.003430531732,8.1873520732,0.019468404823,0.004278838634,4,0,
 133.543739279588,0.003430531732,6.56259522126,33.387124463519,-
 0.001562367553,0.999761985063,0.001189643622,1.000035633078,
 6.55361228043,33.390705679862,-0.010545308383,0.998393501643,
 0.004770859965,1.000142900296),('argv',3,0.002572898799,8.602389572479,
 0.015341480476,0.003371807807,3,0,100.157804459691,0.002572898799,
 6.562174427272,33.387124463519,-0.001983161541,0.999697880267,
 0.001189643622,1.000035633078,6.555183204952,33.38950988822,-
 0.008974383861,0.998632820169,0.003575068323,1.000107083068),('bool',6,
 0.005145797599,7.602389572479,0.027116165854,0.005959692082,6,0,
 200.315608919383,0.005145797599,6.563157471931,33.387124463519,-
 0.001000116882,0.999847639721,0.001189643622,1.000035633078,
 6.551344440194,33.393103448276,-0.012813148618,0.998048013253,
 0.007168628379,1.000214720014),('by_seed',3,0.002572898799,
 8.602389572479,0.015341480476,0.003371807807,3,0,100.157804459691,
 0.002572898799,6.562174427272,33.387124463519,-0.001983161541,
 0.999697880267,0.001189643622,1.000035633078,6.555183204952,
 33.38950988822,-0.008974383861,0.998632820169,0.003575068323,
 1.000107083068),('color',23,0.019725557461,5.663790117143,0.077439385482
 ,0.01701991701,23,0,767.876500857633,0.019725557461,6.564903647767,
 33.387124463519,0.000746058955,1.000113656466,0.001189643622,
 1.000035633078,6.55353283449,33.399825021872,-0.010624754323,
 0.998381398652,0.013890201975,1.000416049515),('correct',5,
 0.004288164666,7.865423978313,0.023378629736,0.005138242452,5,0,
 166.929674099485,0.004288164666,6.56290812081,33.387124463519,-
 0.001249468002,0.999809652955,0.001189643622,1.000035633078,
 6.552353696726,33.391903531438,-0.011803892086,0.998201765889,
 0.005968711541,1.000178779225),('counts',16,0.01372212693,6.1873520732,
 0.058850712105,0.012934429035,16,0,534.174957118353,0.01372212693,
 6.564442026897,33.387124463519,0.000284438085,1.000043332001,
 0.001189643622,1.000035633078,6.549466172965,33.391304347826,-
 0.014691415847,0.997761873379,0.005369527929,1.000160832038),('cube',14,
 0.012006861063,6.379997151143,0.053097665971,0.011670003095,14,0,
 467.403087478559,0.012006861063,6.564270877976,33.387124463519,
 0.000113289164,1.000017258751,0.001189643622,1.000035633078,
 6.548968577929,33.388888888889,-0.015189010884,0.99768606852,
 0.002954068992,1.000088482441),('cube_index',12,0.010291595197,
 6.602389572479,0.047098741514,0.010351537101,12,0,400.631217838765,
 0.010291595197,6.564072208132,33.387124463519,-8.5380681e-05,
 0.999986992896,0.001189643622,1.000035633078,6.548835464635,
 33.400346620451,-0.015322124177,0.997665789712,0.014411800554,
 1.000431672818),('cubes',30,0.025728987993,5.280461477592,0.094171620547
 ,0.020697390048,30,0,1001.578044596913,0.025728987993,6.565239132428,
 33.387124463519,0.001081543616,1.000164765029,0.001189643622,
 1.000035633078,6.560453060589,33.394366197183,-0.003704528223,
 0.999435643009,0.008431377286,1.000252542795),('data',26,0.022298456261,
 5.486912355059,0.084806332377,0.018639052079,26,0,868.034305317324,
 0.022298456261,6.56505866798,33.387124463519,0.000901079168,
 1.000137272629,0.001189643622,1.000035633078,6.556192375609,
 33.40350877193,-0.007965213203,0.998786559723,0.017573952033,
 1.000526387897),('default_factory',3,0.002572898799,8.602389572479,
 0.015341480476,0.003371807807,3,0,100.157804459691,0.002572898799,
 6.562174427272,33.387124463519,-0.001983161541,0.999697880267,
 0.001189643622,1.000035633078,6.555183204952,33.38950988822,-
 0.008974383861,0.998632820169,0.003575068323,1.000107083068),(
 'deficient',3,0.002572898799,8.602389572479,0.015341480476,
 0.003371807807,3,0,100.157804459691,0.002572898799,6.562174427272,
 33.387124463519,-0.001983161541,0.999697880267,0.001189643622,
 1.000035633078,6.555183204952,33.38950988822,-0.008974383861,
 0.998632820169,0.003575068323,1.000107083068),('dict',11,0.009433962264,
 6.727920454563,0.043994708435,0.009669321132,11,0,367.245283018868,
 0.009433962264,6.563959473928,33.387124463519,-0.000198114885,
 0.999969818689,0.001189643622,1.000035633078,6.548923005575,
 33.399134199134,-0.015234583238,0.997679125915,0.013199379237,
 1.000395357485),('digest',4,0.003430531732,8.1873520732,0.019468404823,
 0.004278838634,4,0,133.543739279588,0.003430531732,6.56259522126,
 33.387124463519,-0.001562367553,0.999761985063,0.001189643622,
 1.000035633078,6.55361228043,33.390705679862,-0.010545308383,
 0.998393501643,0.004770859965,1.000142900296),('directory',3,
 0.002572898799,8.602389572479,0.015341480476,0.003371807807,3,0,
 100.157804459691,0.002572898799,6.562174427272,33.387124463519,-
 0.001983161541,0.999697880267,0.001189643622,1.000035633078,
 6.555183204952,33.38950988822,-0.008974383861,0.998632820169,
 0.003575068323,1.000107083068),('duplicate_of',7,0.006003430532,
 7.379997151143,0.030710093932,0.006749579001,7,0,233.70154373928,
 0.006003430532,6.563364832377,33.387124463519,-0.000792756435,
 0.999879229524,0.001189643622,1.000035633078,6.550542949072,
 33.39430543572,-0.01361463974,0.997925912113,0.008370615823,
 1.000250722823),('entry',8,0.006861063465,7.1873520732,0.034181082849,
 0.007512445893,8,0,267.087478559177,0.006861063465,6.563542348339,
 33.387124463519,-0.000615240473,0.999906272745,0.001189643622,
 1.000035633078,6.549919737647,33.395509499136,-0.014237851166,
 0.997830970544,0.009574679239,1.000286787813),('error',44,0.037735849057
 ,4.727920454563,0.123665838981,0.027179739397,44,0,1468.981132075472,
 0.037735849057,6.565720109045,33.387124463519,0.001562520233,
 1.000238038196,0.001189643622,1.000035633078,6.580671775603,
 33.411764705882,0.016514186791,1.002515812055,0.025829885985,
 1.000773675685),('errors',5,0.004288164666,7.865423978313,0.023378629736
 ,0.005138242452,5,0,166.929674099485,0.004288164666,6.56290812081,
 33.387124463519,-0.001249468002,0.999809652955,0.001189643622,
 1.000035633078,6.552353696726,33.391903531438,-0.011803892086,
 0.998201765889,0.005968711541,1.000178779225),('event',17,0.014579759863
 ,6.09988923195,0.061644989184,0.013548565675,17,0,567.560891938251,
 0.014579759863,6.564519475168,33.387124463519,0.000361886356,
 1.000055130662,0.001189643622,1.000035633078,6.549837668812,
 33.392515230635,-0.01431992,0.997818467975,0.006580410738,1.000197101288
 ),('event_colors',6,0.005145797599,7.602389572479,0.027116165854,
 0.005959692082,6,0,200.315608919383,0.005145797599,6.563157471931,
 33.387124463519,-0.001000116882,0.999847639721,0.001189643622,
 1.000035633078,6.551344440194,33.393103448276,-0.012813148618,
 0.998048013253,0.007168628379,1.000214720014),('events',10,
 0.008576329331,6.865423978313,0.040812600977,0.008969945684,10,0,
 333.859348198971,0.008576329331,6.563835430219,33.387124463519,-
 0.000322158593,0.999950921563,0.001189643622,1.000035633078,
 6.549125087477,33.397923875433,-0.015032501336,0.997709911572,
 0.011989055535,1.000359104982),('exc',4,0.003430531732,8.1873520732,
 0.019468404823,0.004278838634,4,0,133.543739279588,0.003430531732,
 6.56259522126,33.387124463519,-0.001562367553,0.999761985063,
 0.001189643622,1.000035633078,6.55361228043,33.390705679862,-
 0.010545308383,0.998393501643,0.004770859965,1.000142900296),(
 'expected_color',5,0.004288164666,7.865423978313,0.023378629736,
 0.005138242452,5,0,166.929674099485,0.004288164666,6.56290812081,
 33.387124463519,-0.001249468002,0.999809652955,0.001189643622,
 1.000035633078,6.552353696726,33.391903531438,-0.011803892086,
 0.998201765889,0.005968711541,1.000178779225),('field',3,0.002572898799,
 8.602389572479,0.015341480476,0.003371807807,3,0,100.157804459691,
 0.002572898799,6.562174427272,33.387124463519,-0.001983161541,
 0.999697880267,0.001189643622,1.000035633078,6.555183204952,
 33.38950988822,-0.008974383861,0.998632820169,0.003575068323,
 1.000107083068),('filename_seed',5,0.004288164666,7.865423978313,
 0.023378629736,0.005138242452,5,0,166.929674099485,0.004288164666,
 6.56290812081,33.387124463519,-0.001249468002,0.999809652955,
 0.001189643622,1.000035633078,6.552353696726,33.391903531438,-
 0.011803892086,0.998201765889,0.005968711541,1.000178779225),('final',5,
 0.004288164666,7.865423978313,0.023378629736,0.005138242452,5,0,
 166.929674099485,0.004288164666,6.56290812081,33.387124463519,-
 0.001249468002,0.999809652955,0.001189643622,1.000035633078,
 6.552353696726,33.391903531438,-0.011803892086,0.998201765889,
 0.005968711541,1.000178779225),('final_entries',5,0.004288164666,
 7.865423978313,0.023378629736,0.005138242452,5,0,166.929674099485,
 0.004288164666,6.56290812081,33.387124463519,-0.001249468002,
 0.999809652955,0.001189643622,1.000035633078,6.552353696726,
 33.391903531438,-0.011803892086,0.998201765889,0.005968711541,
 1.000178779225),('float',10,0.008576329331,6.865423978313,0.040812600977
 ,0.008969945684,10,0,333.859348198971,0.008576329331,6.563835430219,
 33.387124463519,-0.000322158593,0.999950921563,0.001189643622,
 1.000035633078,6.549125087477,33.397923875433,-0.015032501336,
 0.997709911572,0.011989055535,1.000359104982),('fmt',12,0.010291595197,
 6.602389572479,0.047098741514,0.010351537101,12,0,400.631217838765,
 0.010291595197,6.564072208132,33.387124463519,-8.5380681e-05,
 0.999986992896,0.001189643622,1.000035633078,6.548835464635,
 33.400346620451,-0.015322124177,0.997665789712,0.014411800554,
 1.000431672818),('found',5,0.004288164666,7.865423978313,0.023378629736,
 0.005138242452,5,0,166.929674099485,0.004288164666,6.56290812081,
 33.387124463519,-0.001249468002,0.999809652955,0.001189643622,
 1.000035633078,6.552353696726,33.391903531438,-0.011803892086,
 0.998201765889,0.005968711541,1.000178779225),('get',23,0.019725557461,
 5.663790117143,0.077439385482,0.01701991701,23,0,767.876500857633,
 0.019725557461,6.564903647767,33.387124463519,0.000746058955,
 1.000113656466,0.001189643622,1.000035633078,6.55353283449,
 33.399825021872,-0.010624754323,0.998381398652,0.013890201975,
 1.000416049515),('glob',3,0.002572898799,8.602389572479,0.015341480476,
 0.003371807807,3,0,100.157804459691,0.002572898799,6.562174427272,
 33.387124463519,-0.001983161541,0.999697880267,0.001189643622,
 1.000035633078,6.555183204952,33.38950988822,-0.008974383861,
 0.998632820169,0.003575068323,1.000107083068),('group',7,0.006003430532,
 7.379997151143,0.030710093932,0.006749579001,7,0,233.70154373928,
 0.006003430532,6.563364832377,33.387124463519,-0.000792756435,
 0.999879229524,0.001189643622,1.000035633078,6.550542949072,
 33.39430543572,-0.01361463974,0.997925912113,0.008370615823,
 1.000250722823),('headers',5,0.004288164666,7.865423978313,
 0.023378629736,0.005138242452,5,0,166.929674099485,0.004288164666,
 6.56290812081,33.387124463519,-0.001249468002,0.999809652955,
 0.001189643622,1.000035633078,6.552353696726,33.391903531438,-
 0.011803892086,0.998201765889,0.005968711541,1.000178779225),('help',3,
 0.002572898799,8.602389572479,0.015341480476,0.003371807807,3,0,
 100.157804459691,0.002572898799,6.562174427272,33.387124463519,-
 0.001983161541,0.999697880267,0.001189643622,1.000035633078,
 6.555183204952,33.38950988822,-0.008974383861,0.998632820169,
 0.003575068323,1.000107083068),('i',6,0.005145797599,7.602389572479,
 0.027116165854,0.005959692082,6,0,200.315608919383,0.005145797599,
 6.563157471931,33.387124463519,-0.001000116882,0.999847639721,
 0.001189643622,1.000035633078,6.551344440194,33.393103448276,-
 0.012813148618,0.998048013253,0.007168628379,1.000214720014),('in_box',4
 ,0.003430531732,8.1873520732,0.019468404823,0.004278838634,4,0,
 133.543739279588,0.003430531732,6.56259522126,33.387124463519,-
 0.001562367553,0.999761985063,0.001189643622,1.000035633078,
 6.55361228043,33.390705679862,-0.010545308383,0.998393501643,
 0.004770859965,1.000142900296),('inputs',4,0.003430531732,8.1873520732,
 0.019468404823,0.004278838634,4,0,133.543739279588,0.003430531732,
 6.56259522126,33.387124463519,-0.001562367553,0.999761985063,
 0.001189643622,1.000035633078,6.55361228043,33.390705679862,-
 0.010545308383,0.998393501643,0.004770859965,1.000142900296),('int',21,
 0.018010291595,5.795034650422,0.072343954128,0.0159000241,21,0,
 701.104631217839,0.018010291595,6.564788346996,33.387124463519,
 0.000630758183,1.000096091262,0.001189643622,1.000035633078,
 6.552043583493,33.397379912664,-0.01211400532,0.998154522472,
 0.011445092767,1.000342811811),('is_file',4,0.003430531732,8.1873520732,
 0.019468404823,0.004278838634,4,0,133.543739279588,0.003430531732,
 6.56259522126,33.387124463519,-0.001562367553,0.999761985063,
 0.001189643622,1.000035633078,6.55361228043,33.390705679862,-
 0.010545308383,0.998393501643,0.004770859965,1.000142900296),('is_int',
 11,0.009433962264,6.727920454563,0.043994708435,0.009669321132,11,0,
 367.245283018868,0.009433962264,6.563959473928,33.387124463519,-
 0.000198114885,0.999969818689,0.001189643622,1.000035633078,
 6.548923005575,33.399134199134,-0.015234583238,0.997679125915,
 0.013199379237,1.000395357485),('is_number',6,0.005145797599,
 7.602389572479,0.027116165854,0.005959692082,6,0,200.315608919383,
 0.005145797599,6.563157471931,33.387124463519,-0.001000116882,
 0.999847639721,0.001189643622,1.000035633078,6.551344440194,
 33.393103448276,-0.012813148618,0.998048013253,0.007168628379,
 1.000214720014),('isinstance',14,0.012006861063,6.379997151143,
 0.053097665971,0.011670003095,14,0,467.403087478559,0.012006861063,
 6.564270877976,33.387124463519,0.000113289164,1.000017258751,
 0.001189643622,1.000035633078,6.548968577929,33.388888888889,-
 0.015189010884,0.99768606852,0.002954068992,1.000088482441),('item',3,
 0.002572898799,8.602389572479,0.015341480476,0.003371807807,3,0,
 100.157804459691,0.002572898799,6.562174427272,33.387124463519,-
 0.001983161541,0.999697880267,0.001189643622,1.000035633078,
 6.555183204952,33.38950988822,-0.008974383861,0.998632820169,
 0.003575068323,1.000107083068),('items',3,0.002572898799,8.602389572479,
 0.015341480476,0.003371807807,3,0,100.157804459691,0.002572898799,
 6.562174427272,33.387124463519,-0.001983161541,0.999697880267,
 0.001189643622,1.000035633078,6.555183204952,33.38950988822,-
 0.008974383861,0.998632820169,0.003575068323,1.000107083068),('join',4,
 0.003430531732,8.1873520732,0.019468404823,0.004278838634,4,0,
 133.543739279588,0.003430531732,6.56259522126,33.387124463519,-
 0.001562367553,0.999761985063,0.001189643622,1.000035633078,
 6.55361228043,33.390705679862,-0.010545308383,0.998393501643,
 0.004770859965,1.000142900296),('json',4,0.003430531732,8.1873520732,
 0.019468404823,0.004278838634,4,0,133.543739279588,0.003430531732,
 6.56259522126,33.387124463519,-0.001562367553,0.999761985063,
 0.001189643622,1.000035633078,6.55361228043,33.390705679862,-
 0.010545308383,0.998393501643,0.004770859965,1.000142900296),('key',3,
 0.002572898799,8.602389572479,0.015341480476,0.003371807807,3,0,
 100.157804459691,0.002572898799,6.562174427272,33.387124463519,-
 0.001983161541,0.999697880267,0.001189643622,1.000035633078,
 6.555183204952,33.38950988822,-0.008974383861,0.998632820169,
 0.003575068323,1.000107083068),('key_color',3,0.002572898799,
 8.602389572479,0.015341480476,0.003371807807,3,0,100.157804459691,
 0.002572898799,6.562174427272,33.387124463519,-0.001983161541,
 0.999697880267,0.001189643622,1.000035633078,6.555183204952,
 33.38950988822,-0.008974383861,0.998632820169,0.003575068323,
 1.000107083068),('label',18,0.015437392796,6.017427071758,0.064388788132
 ,0.014151608043,18,0,600.946826758148,0.015437392796,6.564592362227,
 33.387124463519,0.000434773414,1.000066234457,0.001189643622,
 1.000035633078,6.550284871998,33.393728222997,-0.013872716815,
 0.997886596014,0.007793403099,1.000233433724),('len',13,0.01114922813,
 6.486912355059,0.050131222232,0.011018027025,13,0,434.017152658662,
 0.01114922813,6.564175524976,33.387124463519,1.7936163e-05,
 1.000002732439,0.001189643622,1.000035633078,6.54885324825,
 33.40156114484,-0.015304340563,0.997668498912,0.015626324942,
 1.000468051143),('line',4,0.003430531732,8.1873520732,0.019468404823,
 0.004278838634,4,0,133.543739279588,0.003430531732,6.56259522126,
 33.387124463519,-0.001562367553,0.999761985063,0.001189643622,
 1.000035633078,6.55361228043,33.390705679862,-0.010545308383,
 0.998393501643,0.004770859965,1.000142900296),('lines',8,0.006861063465,
 7.1873520732,0.034181082849,0.007512445893,8,0,267.087478559177,
 0.006861063465,6.563542348339,33.387124463519,-0.000615240473,
 0.999906272745,0.001189643622,1.000035633078,6.549919737647,
 33.395509499136,-0.014237851166,0.997830970544,0.009574679239,
 1.000286787813),('list',13,0.01114922813,6.486912355059,0.050131222232,
 0.011018027025,13,0,434.017152658662,0.01114922813,6.564175524976,
 33.387124463519,1.7936163e-05,1.000002732439,0.001189643622,
 1.000035633078,6.54885324825,33.40156114484,-0.015304340563,
 0.997668498912,0.015626324942,1.000468051143),('match',15,0.012864493997
 ,6.280461477592,0.056002798016,0.012308503853,15,0,500.789022298456,
 0.012864493997,6.564359407979,33.387124463519,0.000201819166,
 1.000030745631,0.001189643622,1.000035633078,6.549174802874,
 33.39009556907,-0.014982785939,0.997717485338,0.004160749173,
 1.00012462581),('matches',7,0.006003430532,7.379997151143,0.030710093932
 ,0.006749579001,7,0,233.70154373928,0.006003430532,6.563364832377,
 33.387124463519,-0.000792756435,0.999879229524,0.001189643622,
 1.000035633078,6.550542949072,33.39430543572,-0.01361463974,
 0.997925912113,0.008370615823,1.000250722823),('message',4,
 0.003430531732,8.1873520732,0.019468404823,0.004278838634,4,0,
 133.543739279588,0.003430531732,6.56259522126,33.387124463519,-
 0.001562367553,0.999761985063,0.001189643622,1.000035633078,
 6.55361228043,33.390705679862,-0.010545308383,0.998393501643,
 0.004770859965,1.000142900296),('name',36,0.030874785592,5.017427071758,
 0.107376805681,0.023599674896,36,0,1201.893653516295,0.030874785592,
 6.56546842466,33.387124463519,0.001310835847,1.000199695975,
 0.001189643622,1.000035633078,6.568188943369,33.401769911504,
 0.004031354557,1.000614146523,0.015835091607,1.000474304275),('object',4
 ,0.003430531732,8.1873520732,0.019468404823,0.004278838634,4,0,
 133.543739279588,0.003430531732,6.56259522126,33.387124463519,-
 0.001562367553,0.999761985063,0.001189643622,1.000035633078,
 6.55361228043,33.390705679862,-0.010545308383,0.998393501643,
 0.004770859965,1.000142900296),('parser',5,0.004288164666,7.865423978313
 ,0.023378629736,0.005138242452,5,0,166.929674099485,0.004288164666,
 6.56290812081,33.387124463519,-0.001249468002,0.999809652955,
 0.001189643622,1.000035633078,6.552353696726,33.391903531438,-
 0.011803892086,0.998201765889,0.005968711541,1.000178779225),('path',30,
 0.025728987993,5.280461477592,0.094171620547,0.020697390048,30,0,
 1001.578044596913,0.025728987993,6.565239132428,33.387124463519,
 0.001081543616,1.000164765029,0.001189643622,1.000035633078,
 6.560453060589,33.394366197183,-0.003704528223,0.999435643009,
 0.008431377286,1.000252542795),('paths',3,0.002572898799,8.602389572479,
 0.015341480476,0.003371807807,3,0,100.157804459691,0.002572898799,
 6.562174427272,33.387124463519,-0.001983161541,0.999697880267,
 0.001189643622,1.000035633078,6.555183204952,33.38950988822,-
 0.008974383861,0.998632820169,0.003575068323,1.000107083068),('pos',5,
 0.004288164666,7.865423978313,0.023378629736,0.005138242452,5,0,
 166.929674099485,0.004288164666,6.56290812081,33.387124463519,-
 0.001249468002,0.999809652955,0.001189643622,1.000035633078,
 6.552353696726,33.391903531438,-0.011803892086,0.998201765889,
 0.005968711541,1.000178779225),('print',3,0.002572898799,8.602389572479,
 0.015341480476,0.003371807807,3,0,100.157804459691,0.002572898799,
 6.562174427272,33.387124463519,-0.001983161541,0.999697880267,
 0.001189643622,1.000035633078,6.555183204952,33.38950988822,-
 0.008974383861,0.998632820169,0.003575068323,1.000107083068),('r',32,
 0.027444253859,5.1873520732,0.098678517025,0.021687932568,32,0,
 1068.349914236707,0.027444253859,6.565320373088,33.387124463519,
 0.001162784276,1.000177141432,0.001189643622,1.000035633078,
 6.562862095316,33.396825396825,-0.001295493497,0.999802641317,
 0.010890576928,1.000326202546),('re',4,0.003430531732,8.1873520732,
 0.019468404823,0.004278838634,4,0,133.543739279588,0.003430531732,
 6.56259522126,33.387124463519,-0.001562367553,0.999761985063,
 0.001189643622,1.000035633078,6.55361228043,33.390705679862,-
 0.010545308383,0.998393501643,0.004770859965,1.000142900296),('report',
 104,0.089193825043,3.486912355059,0.215576432803,0.047380192558,104,0,
 3472.137221269297,0.089193825043,6.566793559362,33.387124463519,
 0.002635970549,1.000401570272,0.001189643622,1.000035633078,
 6.730723382151,33.431261770245,0.166565793338,1.025375044868,
 0.045326950348,1.001357666053),('reports',19,0.016295025729,
 5.939424559757,0.067084916267,0.014744173141,19,0,634.332761578045,
 0.016295025729,6.564661195707,33.387124463519,0.000503606895,
 1.00007672072,0.001189643622,1.000035633078,6.550803864297,
 33.394943330427,-0.013353724515,0.997965660584,0.00900851053,
 1.000269829513),('resolved',4,0.003430531732,8.1873520732,0.019468404823
 ,0.004278838634,4,0,133.543739279588,0.003430531732,6.56259522126,
 33.387124463519,-0.001562367553,0.999761985063,0.001189643622,
 1.000035633078,6.55361228043,33.390705679862,-0.010545308383,
 0.998393501643,0.004770859965,1.000142900296),('row',4,0.003430531732,
 8.1873520732,0.019468404823,0.004278838634,4,0,133.543739279588,
 0.003430531732,6.56259522126,33.387124463519,-0.001562367553,
 0.999761985063,0.001189643622,1.000035633078,6.55361228043,
 33.390705679862,-0.010545308383,0.998393501643,0.004770859965,
 1.000142900296),('rows',5,0.004288164666,7.865423978313,0.023378629736,
 0.005138242452,5,0,166.929674099485,0.004288164666,6.56290812081,
 33.387124463519,-0.001249468002,0.999809652955,0.001189643622,
 1.000035633078,6.552353696726,33.391903531438,-0.011803892086,
 0.998201765889,0.005968711541,1.000178779225),('seed',12,0.010291595197,
 6.602389572479,0.047098741514,0.010351537101,12,0,400.631217838765,
 0.010291595197,6.564072208132,33.387124463519,-8.5380681e-05,
 0.999986992896,0.001189643622,1.000035633078,6.548835464635,
 33.400346620451,-0.015322124177,0.997665789712,0.014411800554,
 1.000431672818),('seen',4,0.003430531732,8.1873520732,0.019468404823,
 0.004278838634,4,0,133.543739279588,0.003430531732,6.56259522126,
 33.387124463519,-0.001562367553,0.999761985063,0.001189643622,
 1.000035633078,6.55361228043,33.390705679862,-0.010545308383,
 0.998393501643,0.004770859965,1.000142900296),('seen_cubes',3,
 0.002572898799,8.602389572479,0.015341480476,0.003371807807,3,0,
 100.157804459691,0.002572898799,6.562174427272,33.387124463519,-
 0.001983161541,0.999697880267,0.001189643622,1.000035633078,
 6.555183204952,33.38950988822,-0.008974383861,0.998632820169,
 0.003575068323,1.000107083068),('seen_final',3,0.002572898799,
 8.602389572479,0.015341480476,0.003371807807,3,0,100.157804459691,
 0.002572898799,6.562174427272,33.387124463519,-0.001983161541,
 0.999697880267,0.001189643622,1.000035633078,6.555183204952,
 33.38950988822,-0.008974383861,0.998632820169,0.003575068323,
 1.000107083068),('set',6,0.005145797599,7.602389572479,0.027116165854,
 0.005959692082,6,0,200.315608919383,0.005145797599,6.563157471931,
 33.387124463519,-0.001000116882,0.999847639721,0.001189643622,
 1.000035633078,6.551344440194,33.393103448276,-0.012813148618,
 0.998048013253,0.007168628379,1.000214720014),('sorted',21,
 0.018010291595,5.795034650422,0.072343954128,0.0159000241,21,0,
 701.104631217839,0.018010291595,6.564788346996,33.387124463519,
 0.000630758183,1.000096091262,0.001189643622,1.000035633078,
 6.552043583493,33.397379912664,-0.01211400532,0.998154522472,
 0.011445092767,1.000342811811),('status',3,0.002572898799,8.602389572479
 ,0.015341480476,0.003371807807,3,0,100.157804459691,0.002572898799,
 6.562174427272,33.387124463519,-0.001983161541,0.999697880267,
 0.001189643622,1.000035633078,6.555183204952,33.38950988822,-
 0.008974383861,0.998632820169,0.003575068323,1.000107083068),('str',22,
 0.018867924528,5.727920454563,0.07491116818,0.016464255981,22,0,
 734.490566037736,0.018867924528,6.564847339057,33.387124463519,
 0.000689750244,1.000105078258,0.001189643622,1.000035633078,
 6.552758335741,33.398601398601,-0.011399253071,0.998263409597,
 0.012666578704,1.000379398653),('sum',6,0.005145797599,7.602389572479,
 0.027116165854,0.005959692082,6,0,200.315608919383,0.005145797599,
 6.563157471931,33.387124463519,-0.001000116882,0.999847639721,
 0.001189643622,1.000035633078,6.551344440194,33.393103448276,-
 0.012813148618,0.998048013253,0.007168628379,1.000214720014),('summary',
 9,0.007718696398,7.017427071758,0.037544586712,0.008251689319,9,0,
 300.473413379074,0.007718696398,6.563697549599,33.387124463519,-
 0.000460039214,0.999929916489,0.001189643622,1.000035633078,
 6.549452800116,33.396715643907,-0.014704788697,0.997759836126,
 0.01078082401,1.000322915146),('total_counted',3,0.002572898799,
 8.602389572479,0.015341480476,0.003371807807,3,0,100.157804459691,
 0.002572898799,6.562174427272,33.387124463519,-0.001983161541,
 0.999697880267,0.001189643622,1.000035633078,6.555183204952,
 33.38950988822,-0.008974383861,0.998632820169,0.003575068323,
 1.000107083068),('type',6,0.005145797599,7.602389572479,0.027116165854,
 0.005959692082,6,0,200.315608919383,0.005145797599,6.563157471931,
 33.387124463519,-0.001000116882,0.999847639721,0.001189643622,
 1.000035633078,6.551344440194,33.393103448276,-0.012813148618,
 0.998048013253,0.007168628379,1.000214720014),('unique',6,0.005145797599
 ,7.602389572479,0.027116165854,0.005959692082,6,0,200.315608919383,
 0.005145797599,6.563157471931,33.387124463519,-0.001000116882,
 0.999847639721,0.001189643622,1.000035633078,6.551344440194,
 33.393103448276,-0.012813148618,0.998048013253,0.007168628379,
 1.000214720014),('valid',6,0.005145797599,7.602389572479,0.027116165854,
 0.005959692082,6,0,200.315608919383,0.005145797599,6.563157471931,
 33.387124463519,-0.001000116882,0.999847639721,0.001189643622,
 1.000035633078,6.551344440194,33.393103448276,-0.012813148618,
 0.998048013253,0.007168628379,1.000214720014),('value',30,0.025728987993
 ,5.280461477592,0.094171620547,0.020697390048,30,0,1001.578044596913,
 0.025728987993,6.565239132428,33.387124463519,0.001081543616,
 1.000164765029,0.001189643622,1.000035633078,6.560453060589,
 33.394366197183,-0.003704528223,0.999435643009,0.008431377286,
 1.000252542795),('verified',18,0.015437392796,6.017427071758,
 0.064388788132,0.014151608043,18,0,600.946826758148,0.015437392796,
 6.564592362227,33.387124463519,0.000434773414,1.000066234457,
 0.001189643622,1.000035633078,6.550284871998,33.393728222997,-
 0.013872716815,0.997886596014,0.007793403099,1.000233433724),(
 'verified_percent',3,0.002572898799,8.602389572479,0.015341480476,
 0.003371807807,3,0,100.157804459691,0.002572898799,6.562174427272,
 33.387124463519,-0.001983161541,0.999697880267,0.001189643622,
 1.000035633078,6.555183204952,33.38950988822,-0.008974383861,
 0.998632820169,0.003575068323,1.000107083068),('warn',3,0.002572898799,
 8.602389572479,0.015341480476,0.003371807807,3,0,100.157804459691,
 0.002572898799,6.562174427272,33.387124463519,-0.001983161541,
 0.999697880267,0.001189643622,1.000035633078,6.555183204952,
 33.38950988822,-0.008974383861,0.998632820169,0.003575068323,
 1.000107083068),('warnings',4,0.003430531732,8.1873520732,0.019468404823
 ,0.004278838634,4,0,133.543739279588,0.003430531732,6.56259522126,
 33.387124463519,-0.001562367553,0.999761985063,0.001189643622,
 1.000035633078,6.55361228043,33.390705679862,-0.010545308383,
 0.998393501643,0.004770859965,1.000142900296),('widths',3,0.002572898799
 ,8.602389572479,0.015341480476,0.003371807807,3,0,100.157804459691,
 0.002572898799,6.562174427272,33.387124463519,-0.001983161541,
 0.999697880267,0.001189643622,1.000035633078,6.555183204952,
 33.38950988822,-0.008974383861,0.998632820169,0.003575068323,
 1.000107083068)])
EXPECTED_SUMMARY=[0.158662092624,6.302702702703,3.0,10.247491096677]
EXPECTED_BANDS={'above_mean':['EXPECTED_COLORS','FileReport','Optional',
 'Path','__name__','add','append','color','counts','cube','cube_index',
 'cubes','data','dict','duplicate_of','entry','error','event','events',
 'float','fmt','get','group','int','is_int','isinstance','label','len',
 'lines','list','match','matches','name','path','r','report','reports',
 'seed','sorted','str','summary','value','verified'],'at_mean':[],
 'below_mean':['ArgumentParser','EVENT_FIELDS','FINAL_FIELDS',
 'FINAL_KEY_RE','IGNORECASE','Iterable','JSONDecodeError','OSError',
 'REQUIRED_FIELDS','SEED_RE','Sequence','SystemExit','ValueError',
 '__file__','absolute','action','add_argument','aggregate','all',
 'analyze_file','any','argparse','args','argv','asdict','belt','bool',
 'build_parser','by_seed','c','candidates','cell','cells','colno',
 'compile','correct','cwd','dataclass','default_factory','deficient',
 'description','digest','directory','discover_inputs','dumps','encoding',
 'enumerate','errors','event_colors','exc','expanduser','expected_color',
 'extend','field','file','filename_seed','final','final_entries',
 'final_in_correct_box','found','glob','glob_module','hashlib','headers',
 'help','hexdigest','i','in_box','indent','index','inputs','is_dir',
 'is_file','is_number','isfinite','item','items','join','json','key',
 'key_color','line','lineno','ljust','loads','lower','main',
 'mark_duplicates','math','max','message','msg','names','nargs','object',
 'p','parent','parse_args','parse_filename_seed','parser','paths',
 'payload','pos','print','property','range','re','read_bytes','read_text'
 ,'render_text','resolve','resolved','row','rows','rstrip','script_dir',
 'search','seen','seen_cubes','seen_final','self','set','setattr',
 'setdefault','sha256','sim_time','status','stderr','strict_warnings',
 'sum','sys','total_counted','type','unique','v','valid','values',
 'verified_percent','w','warn','warnings','widths']}
EXPECTED_BAND_COUNTS={'above_mean':43,'at_mean':0,'below_mean':142}
EXPECTED_TOP_SHARES=[0.089193825043,0.210977701544,0.324185248714]
EXPECTED_TOP10=[(1,'report',104),(2,'error',44),(3,'name',36),(4,'r',32),
 (5,'cubes',30),(6,'path',30),(7,'value',30),(8,'data',26),(9,'color',23)
 ,(10,'get',23)]
EXPECTED_BOTTOM10=[(1,'Iterable',1),(2,'JSONDecodeError',1),(3,
 'SystemExit',1),(4,'ValueError',1),(5,'__file__',1),(6,'absolute',1),(7,
 'all',1),(8,'asdict',1),(9,'colno',1),(10,'dataclass',1)]
EXPECTED_FOF={1:43,2:37,3:25,4:17,5:11,6:9,7:5,8:3,9:2,10:2,11:3,12:3,13:
 2,14:2,15:2,16:1,17:2,18:2,19:1,21:2,22:1,23:2,26:1,30:3,32:1,36:1,44:1,
 104:1}
EXPECTED_FIRST10=['REQUIRED_FIELDS','EXPECTED_COLORS','EVENT_FIELDS',
 'FINAL_FIELDS','SEED_RE','compile','re','IGNORECASE','re','FINAL_KEY_RE'
 ]
EXPECTED_LAST10=['any','warnings','report','report','reports','deficient'
 ,'deficient','__name__','SystemExit','main']
EXPECTED_SHA256=(
 "9148777b5557006514eae1be868e415d2bb23a4d603b8449944e8c6534db0015")
EXPECTED_DOC_ANCHORS=[]
EXPECTED_DOC_OCCURRENCES=0
