"""Pinned EXPECTED tables and comparator core segment for #9945 identifier-heptaquadragesary-escape
(scripts/closure_report.py); split from the test module so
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
EXPECTED_TOTAL=345
EXPECTED_DISTINCT=102
EXPECTED_MAX_FREQUENCY=26
EXPECTED_MAX_SORTED=['path']
EXPECTED_MIN_FREQUENCY=1
EXPECTED_MIN_SORTED=['ArgumentParser','DictReader','OSError','__doc__',
 '__file__','__name__','abspath','action','append','argparse','ceil',
 'description','dirname','encoding','exc','exit','floor','format','get',
 'group','hashlib','help','hexdigest','items','iter','join','md5','nargs'
 ,'newline','parse_args','re','read','search','strip','update']
EXPECTED_PLUGIN=(4.224324630117,6.094412194975,1.834600876628,
 68.328341058215,0.913372856589,0.086627143411,0.400648183167)
EXPECTED_HEPTAQUADRAGESARY=((10416,30.191304347826,7.0,24.096892152851,
 4.953932123712,0.201859850928,8313.427792733757,8001,2415,0.76814516129,
 0.23185483871,345,345,0,0,1,2,0,345,1.0,1.0,0.0,(0.0,0.0,0,0,0.0),(0.0,
 0.0,0,0,0.0),(7.0,7.0,7,7,0.0),(),(),(),(('literal',345,1.0),),((
 'header',216,0.020737327189),('header_crlf',16,0.00153609831),(
 'x_marker_chars',2416,0.231950844854),('heptaquadragesary_digit_chars',
 4832,0.463901689708),('backslash_chars',2416,0.231950844854),(
 'hexaquadragesary_digit_chars',0,0.0),('x_chars',0,0.0),(
 'octal_digit_chars',0,0.0),('hex_digit_chars',0,0.0),('other_body_chars'
 ,0,0.0),('line_crlfs',288,0.027649769585),('final_crlf',16,0.00153609831
 ),('footer',200,0.019201228879),('footer_crlf',16,0.00153609831)),(7,64,
 64),(1,2,0),(345,1,345),(('path',26),('values',18),('stats',15),('str',
 12),('float',11),('print',10),('ordered',8),('os',8),('digest',7),(
 'fail_mm',7)),(('ArgumentParser',1),('DictReader',1),('OSError',1),(
 '__doc__',1),('__file__',1),('__name__',1),('abspath',1),('action',1),(
 'append',1),('argparse',1)),(True,345,10416,0),(('fixed_length',2415.0,-
 8001.0,0.23185483871),('stored',2768.0,-7648.0,0.26574500768),('byte_8n'
 ,2760.0,-7656.0,0.264976958525)),(('ml_2',0,0.0),('ml_3',0,0.0),(
 'ml_4_6',0,0.0),('ml_7_12',0,0.0),('ml_13_32',0,0.0),('ml_33_plus',0,0.0
 )),(('of_1',0,0.0),('of_2',0,0.0),('of_3_4',0,0.0),('of_5_8',0,0.0),(
 'of_9_32',0,0.0),('of_33_plus',0,0.0)),(('entry',1,1.0),('header_block',
 2,2.0),('extra_block',0,0.0),('token',345,1.0),('literal',345,1.0),(
 'rep_match',0,0.0),('explicit_match',0,0.0),('match',0,0.0),('covered',
 345,1.0)),(64,64,0,29),((0,345,'icosididary','wlit',345,232,2416,1,302),
 ),(216,8001,144,88,1,18,2416,302,8001,0.76814516129,1302,1,0,1,11,2415,1
 ,144,0,1302,(73,68,69,78,84,73,70,73,69,82,83),1,(('header',29),(
 'data_bytes',302),('lines',19),('encoded_chars',1208),('line_breaks',18)
 ,('escape_count',302),('text_bytes',1302),('x_marker_count',302),(
 'heptaquadragesary_digit_count',604),('backslase_count',302),(
 'hexaquadragesary_digit_count',0),('x_count',0),('octal_digit_count',0),
 ('first_escape_pos',0),('max_line_len',64),('mean_line_len',
 63.578947368421),('hex_digit_count',0),('digit_distribution',(75,69,60,
 58,58,25,11,3,11,9,14,6,2,7,8,8,6,7,9,7,7,7,4,8,9,8,6,8,6,9,2,1,5,2,5,6,
 5,3,7,7,8,3,4,6,6,6,3)),('other_body_chars',0),('body_chars',1208),(
 'total_digit_count',604)),302,320,320,18,2,0,(
 '-----BEGIN IDENTIFIERS-----','IDENTIFIERS',64,'primary',64,302,19,29,
 1208,18,1,1302,1208,19,302,27,27,1302,64,'wlit',29,1),((73,68,69,78,84,
 73,70,73,69,82,83),(45,45,45,45,45,66,69,71,73,78),(54,52),(45,45,45,45,
 45,66,69,71,73,78,32,73,68,69,78,84,73,70,73,69,82,83,45,45,45,45,45),(
 45,45,45,45,45,69,78,68,32,73,68,69,78,84,73,70,73,69,82,83,45,45,45,45,
 45),(45,45,45,45,45,69,78,68)),(19,1208,18,1208),((45,45,45,45,45,69,78,
 68,32,73,68,69,78,84,73,70,73,69,82,83,45,45,45,45,45,13,10),(73,68,69,
 78,84,73,70,73,69,82,83)),('-----BEGIN',),11,64,29,0,'IDENTIFIERS',(0,11
 ,0))),(('heptaquadragesary',10416.0,0.0,1.0,0.0,1.0),('hexaquadragesary'
 ,10416.0,0.0,1.0,0.0,1.0),('pentaquadragesary',10416.0,0.0,1.0,0.0,1.0),
 ('tetraquadragesary',10416.0,0.0,1.0,0.0,1.0),('triquadragesary',10416.0
 ,0.0,1.0,0.0,1.0),('duoquadragesary',10416.0,0.0,1.0,0.0,1.0),(
 'henaquadragesary',10416.0,0.0,1.0,0.0,1.0),('quadragesary',10416.0,0.0,
 1.0,0.0,1.0),('enneatriacontary',10416.0,0.0,1.0,0.0,1.0),(
 'octatriacontary',10416.0,0.0,1.0,0.0,1.0),('heptatriacontary',10416.0,
 0.0,1.0,0.0,1.0),('hexatriacontary',10416.0,0.0,1.0,0.0,1.0),(
 'pentatriacontary',10416.0,0.0,1.0,0.0,1.0),('tetratriacontary',10416.0,
 0.0,1.0,0.0,1.0),('tritriacontary',10416.0,0.0,1.0,0.0,1.0),(
 'dotriacontary',10416.0,0.0,1.0,0.0,1.0),('hentriacontary',10416.0,0.0,
 1.0,0.0,1.0),('triacontary',10416.0,0.0,1.0,0.0,1.0),('enneaicosary',
 10416.0,0.0,1.0,0.0,1.0),('octaicosary',10416.0,0.0,1.0,0.0,1.0),(
 'heptaicosary',10416.0,0.0,1.0,0.0,1.0),('hexaicosary',10416.0,0.0,1.0,
 0.0,1.0),('pentaicosary',10416.0,0.0,1.0,0.0,1.0),('icositetradary',
 10416.0,0.0,1.0,0.0,1.0),('icositridary',10416.0,0.0,1.0,0.0,1.0),(
 'icosididary',10416.0,0.0,1.0,0.0,1.0),('icosihenary',10416.0,0.0,1.0,
 0.0,1.0),('icosary',10416.0,0.0,1.0,0.0,1.0),('enneadecary',10416.0,0.0,
 1.0,0.0,1.0),('octodecary',10416.0,0.0,1.0,0.0,1.0),('heptadecary',
 10416.0,0.0,1.0,0.0,1.0),('hexadecary',10416.0,0.0,1.0,0.0,1.0),(
 'pentadecary',12912.0,-2496.0,0.806691449814,2496.0,1.239631336406),(
 'tetradecary',12912.0,-2496.0,0.806691449814,2496.0,1.239631336406),(
 'tridecary',12912.0,-2496.0,0.806691449814,2496.0,1.239631336406),(
 'duodecary',12912.0,-2496.0,0.806691449814,2496.0,1.239631336406),(
 'undecary',12912.0,-2496.0,0.806691449814,2496.0,1.239631336406),(
 'nonary',12912.0,-2496.0,0.806691449814,2496.0,1.239631336406),(
 'octonary',12912.0,-2496.0,0.806691449814,2496.0,1.239631336406),(
 'septenary',12912.0,-2496.0,0.806691449814,2496.0,1.239631336406),(
 'senary',15408.0,-4992.0,0.676012461059,4992.0,1.479262672811),(
 'quinary',15408.0,-4992.0,0.676012461059,4992.0,1.479262672811),(
 'quaternary',15408.0,-4992.0,0.676012461059,4992.0,1.479262672811),(
 'ternary',20384.0,-9968.0,0.510989010989,9968.0,1.956989247312),(
 'decimal',12912.0,-2496.0,0.806691449814,2496.0,1.239631336406),(
 'binary',25376.0,-14960.0,0.410466582598,14960.0,2.436251920123),('hex',
 10416.0,0.0,1.0,0.0,1.0),('octal',10416.0,0.0,1.0,0.0,1.0),('shell',
 22880.0,-12464.0,0.455244755245,12464.0,2.196620583717),('regex',17904.0
 ,-7488.0,0.581769436997,7488.0,1.718894009217),('js',17904.0,-7488.0,
 0.581769436997,7488.0,1.718894009217),('css',17904.0,-7488.0,
 0.581769436997,7488.0,1.718894009217),('hent',17904.0,-7488.0,
 0.581769436997,7488.0,1.718894009217),('uesc',15408.0,-4992.0,
 0.676012461059,4992.0,1.479262672811),('utf7',7120.0,3296.0,
 1.462921348315,-3296.0,0.68356374808),('puny',4936.0,5480.0,
 2.110210696921,-5480.0,0.473886328725),('pct',6496.0,3920.0,
 1.603448275862,-3920.0,0.623655913978),('qp',6024.0,4392.0,
 1.729083665339,-4392.0,0.578341013825),('base91',3520.0,6896.0,
 2.959090909091,-6896.0,0.337941628264),('z85',3584.0,6832.0,2.90625,-
 6832.0,0.344086021505),('base45',4200.0,6216.0,2.48,-6216.0,
 0.403225806452),('base62',3800.0,6616.0,2.741052631579,-6616.0,
 0.364823348694),('base58',3856.0,6560.0,2.701244813278,-6560.0,
 0.37019969278),('base85',3568.0,6848.0,2.919282511211,-6848.0,
 0.342549923195),('base16',5440.0,4976.0,1.914705882353,-4976.0,
 0.522273425499),('base32',4480.0,5936.0,2.325,-5936.0,0.430107526882),(
 'base64',3792.0,6624.0,2.746835443038,-6624.0,0.364055299539),('yenc',
 3144.0,7272.0,3.312977099237,-7272.0,0.301843317972),('xxe',3600.0,
 6816.0,2.893333333333,-6816.0,0.345622119816),('uue',3600.0,6816.0,
 2.893333333333,-6816.0,0.345622119816),('hqx',4136.0,6280.0,
 2.518375241779,-6280.0,0.39708141321),('hog',2608.0,7808.0,
 3.993865030675,-7808.0,0.250384024578),('grp',2672.0,7744.0,
 3.898203592814,-7744.0,0.256528417819),('wad',2640.0,7776.0,
 3.945454545455,-7776.0,0.253456221198),('pak',3024.0,7392.0,
 3.444444444444,-7392.0,0.290322580645),('zoo',3136.0,7280.0,
 3.321428571429,-7280.0,0.301075268817),('arc',2664.0,7752.0,
 3.90990990991,-7752.0,0.255760368664),('lha',2728.0,7688.0,
 3.818181818182,-7688.0,0.261904761905),('arj',3328.0,7088.0,
 3.129807692308,-7088.0,0.319508448541),('cab',3056.0,7360.0,
 3.408376963351,-7360.0,0.293394777266),('rar',2824.0,7592.0,
 3.688385269122,-7592.0,0.271121351767),('ar',2960.0,7456.0,
 3.518918918919,-7456.0,0.284178187404),('cpio',8192.0,2224.0,1.271484375
 ,-2224.0,0.786482334869),('tar',81920.0,-71504.0,0.1271484375,71504.0,
 7.864823348694),('7z',3232.0,7184.0,3.222772277228,-7184.0,
 0.310291858679),('zip',3376.0,7040.0,3.085308056872,-7040.0,
 0.324116743472),('zlib',2464.0,7952.0,4.227272727273,-7952.0,
 0.236559139785),('gzip',2560.0,7856.0,4.06875,-7856.0,0.245775729647),(
 'xz',2880.0,7536.0,3.616666666667,-7536.0,0.276497695853),('bzip2',
 2718.0,7698.0,3.832229580574,-7698.0,0.260944700461),('lzx',2472.0,
 7944.0,4.21359223301,-7944.0,0.23732718894),('lznt1',2583.0,7833.0,
 4.032520325203,-7833.0,0.247983870968),('lzrw',2567.0,7849.0,
 4.057654850019,-7849.0,0.246447772657),('lzjb',2567.0,7849.0,
 4.057654850019,-7849.0,0.246447772657),('lzf',2415.0,8001.0,
 4.313043478261,-8001.0,0.23185483871),('lzma',3142.0,7274.0,
 3.315085932527,-7274.0,0.301651305684),('lzo',2479.0,7937.0,
 4.201694231545,-7937.0,0.237999231951),('snappy',2396.0,8020.0,
 4.347245409015,-8020.0,0.230030721966),('lz4',2468.0,7948.0,
 4.220421393841,-7948.0,0.236943164363),('zstd',2712.0,7704.0,
 3.840707964602,-7704.0,0.260368663594),('brotli',4345.0,6071.0,
 2.397238204833,-6071.0,0.417146697389),('deflate',2667.0,7749.0,
 3.905511811024,-7749.0,0.256048387097),('lzss',2386.0,8030.0,
 4.365465213747,-8030.0,0.229070660522),('lzw',2419.0,7997.0,
 4.305911533692,-7997.0,0.232238863287),('lz77',2386.0,8030.0,
 4.365465213747,-8030.0,0.229070660522),('adaptive_huffman',2694.0,7722.0
 ,3.866369710468,-7722.0,0.258640552995),('elias_delta',2676.0,7740.0,
 3.892376681614,-7740.0,0.256912442396),('elias_gamma',2751.0,7665.0,
 3.786259541985,-7665.0,0.264112903226),('elias_omega',3009.0,7407.0,
 3.461615154536,-7407.0,0.288882488479),('package_merge',2117.0,8299.0,
 4.92017005196,-8299.0,0.20324500768),('golomb',2156.0,8260.0,
 4.831168831169,-8260.0,0.206989247312),('huffman',2117.0,8299.0,
 4.92017005196,-8299.0,0.20324500768),('shannon_length',2262.0,8154.0,
 4.604774535809,-8154.0,0.217165898618),('fixed_length',2415.0,8001.0,
 4.313043478261,-8001.0,0.23185483871),('byte_8n',2760.0,7656.0,
 3.773913043478,-7656.0,0.264976958525),('arithmetic_ideal',
 2102.572207266243,8313.427792733757,4.953932123712,-8313.427792733757,
 0.201859850928),('arithmetic_terminated',2104.572207266243,
 8311.427792733757,4.949224343093,-8311.427792733757,0.202051863217),(
 'adaptive_arithmetic',2272.794159655549,8143.205840344452,4.582905123964
 ,-8143.205840344452,0.218202204268),('tans',2115.0,8301.0,4.924822695035
 ,-8301.0,0.203052995392),('rans',2128.0,8288.0,4.894736842105,-8288.0,
 0.204301075269),('dmc',2564.866614035145,7851.133385964855,
 4.061029896449,-7851.133385964855,0.246242954496),('repair',2568.0,
 7848.0,4.056074766355,-7848.0,0.246543778802),('ctw',2180.793490688637,
 8235.206509311363,4.776243163084,-8235.206509311363,0.209369574759),(
 'ppm',2268.635195651506,8147.364804348494,4.591306711615,-
 8147.364804348494,0.217802918169),('bwt_mtf',2068.350555445822,
 8347.649444554178,5.035896827342,-8347.649444554178,0.198574362082),(
 'lz78',2820.0,7596.0,3.693617021277,-7596.0,0.270737327189)),([(1,0,
 'literal',1,1,('COLUMN',1),7,7),(2,0,'literal',2,1,('percentile',72),7,
 14),(3,0,'literal',3,1,('values',99),7,21),(4,0,'literal',4,1,('list',54
 ),7,28),(5,0,'literal',5,1,('float',35),7,35),(6,0,'literal',6,1,('pct',
 71),7,42),(7,0,'literal',7,1,('float',35),7,49),(8,0,'literal',8,1,(
 'float',35),7,56),(9,0,'literal',9,1,('values',99),7,63),(10,0,'literal'
 ,10,1,('ValueError',4),7,70)],[(336,0,'literal',336,1,('ValueError',4),7
 ,2352),(337,0,'literal',337,1,('print',73),7,2359),(338,0,'literal',338,
 1,('exc',29),7,2366),(339,0,'literal',339,1,('file',33),7,2373),(340,0,
 'literal',340,1,('stderr',88),7,2380),(341,0,'literal',341,1,('sys',93),
 7,2387),(342,0,'literal',342,1,('__name__',7),7,2394),(343,0,'literal',
 343,1,('exit',30),7,2401),(344,0,'literal',344,1,('sys',93),7,2408),(345
 ,0,'literal',345,1,('main',56),7,2415)]),((1,1,496,496.0,496.0,0.0,0.0,
 0.0,0.0,0.0,0.0),(2,2,496,248.0,248.0,0.0,1.0,-248.0,0.5,-248.0,0.5),(4,
 4,496,124.0,124.0,0.0,1.0,-124.0,0.5,-124.0,0.5),(8,8,560,70.0,70.0,64.0
 ,1.129032258065,-54.0,0.564516129032,-54.0,0.564516129032),(16,16,720,
 45.0,45.0,160.0,1.285714285714,-25.0,0.642857142857,-25.0,0.642857142857
 ),(32,32,1120,35.0,35.0,400.0,1.555555555556,-10.0,0.777777777778,-10.0,
 0.777777777778),(64,64,1776,27.75,27.75,656.0,1.585714285714,-7.25,
 0.792857142857,-7.25,0.792857142857),(128,128,3616,28.25,28.25,1840.0,
 2.036036036036,0.5,1.018018018018,0.5,1.018018018018),(256,256,7840,
 30.625,30.625,4224.0,2.16814159292,2.375,1.08407079646,2.375,
 1.08407079646),(345,345,10416,30.191304347826,30.191304347826,2576.0,
 1.328571428571,-0.433695652174,0.985838509317,-0.433695652174,
 0.985838509317)))
EXPECTED_PRIMARY=30.191304347826
EXPECTED_VARIANTS=((('line_76',10368,30.052173913043,7953,2415,345,0,0,-
 0.139130434783,0.995391705069,True),('line_72',10384,30.098550724638,
 7969,2415,345,0,0,-0.092753623188,0.996927803379,True),('no_wrapping',
 10128,29.35652173913,7713,2415,345,0,0,-0.834782608696,0.972350230415,
 True),('escape_boundary_60',10448,30.284057971014,8033,2415,345,0,0,
 0.092753623188,1.003072196621,True),('minimal_heptaquadragesary',9888,
 28.660869565217,7473,2415,345,0,0,-1.530434782609,0.94930875576,True),(
 'hexaquadragesary_escape',10416,30.191304347826,8001,2415,345,0,0,0.0,
 1.0,True),('pentaquadragesary_escape',10416,30.191304347826,8001,2415,
 345,0,0,0.0,1.0,True),('tetraquadragesary_escape',10416,30.191304347826,
 8001,2415,345,0,0,0.0,1.0,True),('triquadragesary_escape',10416,
 30.191304347826,8001,2415,345,0,0,0.0,1.0,True),(
 'duoquadragesary_escape',10416,30.191304347826,8001,2415,345,0,0,0.0,1.0
 ,True),('henaquadragesary_escape',10416,30.191304347826,8001,2415,345,0,
 0,0.0,1.0,True),('quadragesary_escape',10416,30.191304347826,8001,2415,
 345,0,0,0.0,1.0,True),('enneatriacontary_escape',10416,30.191304347826,
 8001,2415,345,0,0,0.0,1.0,True),('octatriacontary_escape',10416,
 30.191304347826,8001,2415,345,0,0,0.0,1.0,True),(
 'heptatriacontary_escape',10416,30.191304347826,8001,2415,345,0,0,0.0,
 1.0,True),('hexatriacontary_escape',10416,30.191304347826,8001,2415,345,
 0,0,0.0,1.0,True),('pentatriacontary_escape',10416,30.191304347826,8001,
 2415,345,0,0,0.0,1.0,True),('tetratriacontary_escape',10416,
 30.191304347826,8001,2415,345,0,0,0.0,1.0,True),('tritriacontary_escape'
 ,10416,30.191304347826,8001,2415,345,0,0,0.0,1.0,True),(
 'dotriacontary_escape',10416,30.191304347826,8001,2415,345,0,0,0.0,1.0,
 True),('hentriacontary_escape',10416,30.191304347826,8001,2415,345,0,0,
 0.0,1.0,True),('triacontary_escape',10416,30.191304347826,8001,2415,345,
 0,0,0.0,1.0,True),('enneaicosary_escape',10416,30.191304347826,8001,2415
 ,345,0,0,0.0,1.0,True),('octaicosary_escape',10416,30.191304347826,8001,
 2415,345,0,0,0.0,1.0,True),('heptaicosary_escape',10416,30.191304347826,
 8001,2415,345,0,0,0.0,1.0,True),('hexaicosary_escape',10416,
 30.191304347826,8001,2415,345,0,0,0.0,1.0,True),('pentaicosary_escape',
 10416,30.191304347826,8001,2415,345,0,0,0.0,1.0,True),(
 'icositetradary_escape',10416,30.191304347826,8001,2415,345,0,0,0.0,1.0,
 True),('icositridary_escape',10416,30.191304347826,8001,2415,345,0,0,0.0
 ,1.0,True),('icosididary_escape',10416,30.191304347826,8001,2415,345,0,0
 ,0.0,1.0,True),('icosihenary_escape',10416,30.191304347826,8001,2415,345
 ,0,0,0.0,1.0,True),('icosary_escape',10416,30.191304347826,8001,2415,345
 ,0,0,0.0,1.0,True),('enneadecary_escape',10416,30.191304347826,8001,2415
 ,345,0,0,0.0,1.0,True),('octodecary_escape',10416,30.191304347826,8001,
 2415,345,0,0,0.0,1.0,True),('heptadecary_escape',10416,30.191304347826,
 8001,2415,345,0,0,0.0,1.0,True),('hexadecary_escape',10416,
 30.191304347826,8001,2415,345,0,0,0.0,1.0,True),('pentadecary_escape',
 12912,37.426086956522,10497,2415,345,0,0,7.234782608696,1.239631336406,
 True),('tetradecary_escape',12912,37.426086956522,10497,2415,345,0,0,
 7.234782608696,1.239631336406,True),('tridecary_escape',12912,
 37.426086956522,10497,2415,345,0,0,7.234782608696,1.239631336406,True),(
 'duodecary_escape',12912,37.426086956522,10497,2415,345,0,0,
 7.234782608696,1.239631336406,True),('undecary_escape',12912,
 37.426086956522,10497,2415,345,0,0,7.234782608696,1.239631336406,True),(
 'nonary_escape',12912,37.426086956522,10497,2415,345,0,0,7.234782608696,
 1.239631336406,True),('octonary_escape',12912,37.426086956522,10497,2415
 ,345,0,0,7.234782608696,1.239631336406,True),('septenary_escape',12912,
 37.426086956522,10497,2415,345,0,0,7.234782608696,1.239631336406,True),(
 'senary_escape',15408,44.660869565217,12993,2415,345,0,0,14.469565217391
 ,1.479262672811,True),('quinary_escape',15408,44.660869565217,12993,2415
 ,345,0,0,14.469565217391,1.479262672811,True),('quaternary_escape',15408
 ,44.660869565217,12993,2415,345,0,0,14.469565217391,1.479262672811,True)
 ,('ternary_escape',20384,59.084057971014,17969,2415,345,0,0,
 28.892753623188,1.956989247312,True),('decimal_escape',12912,
 37.426086956522,10497,2415,345,0,0,7.234782608696,1.239631336406,True),(
 'decimal_entity',15408,44.660869565217,12993,2415,345,0,0,
 14.469565217391,1.479262672811,True),('binary_escape',25376,
 73.553623188406,22961,2415,345,0,0,43.36231884058,2.436251920123,True),(
 'hex_escape',10416,30.191304347826,8001,2415,345,0,0,0.0,1.0,True),(
 'octal_escape',10416,30.191304347826,8001,2415,345,0,0,0.0,1.0,True),(
 'shell_escape',22880,66.31884057971,20465,2415,345,0,0,36.127536231884,
 2.196620583717,True),('regex_escape',17904,51.895652173913,15489,2415,
 345,0,0,21.704347826087,1.718894009217,True),('js_escape',17904,
 51.895652173913,15489,2415,345,0,0,21.704347826087,1.718894009217,True),
 ('css_escape',17904,51.895652173913,15489,2415,345,0,0,21.704347826087,
 1.718894009217,True),('html_entity',17904,51.895652173913,15489,2415,345
 ,0,0,21.704347826087,1.718894009217,True),('chr_printable',7600,
 22.028985507246,5185,2415,345,0,0,-8.16231884058,0.729646697389,True),(
 'checksum_double_sha256',10560,30.608695652174,8145,2415,345,0,0,
 0.417391304348,1.013824884793,True),('lf',10248,29.704347826087,7833,
 2415,345,0,0,-0.486956521739,0.983870967742,True),('longer_label',10496,
 30.423188405797,8081,2415,345,0,0,0.231884057971,1.007680491551,True),(
 'no_header_footer',9968,28.892753623188,7553,2415,345,0,0,-
 1.298550724638,0.956989247312,True),('header_footer_excluded',9968,
 28.892753623188,7553,2415,345,0,0,-1.298550724638,0.956989247312,True),(
 'crlfs_excluded',10080,29.217391304348,7665,2415,345,0,0,-0.973913043478
 ,0.967741935484,True),('container_excluded',2415,7.0,0,2415,345,0,0,-
 23.191304347826,0.23185483871,True),('data_8bit',11840,34.31884057971,
 9080,2760,345,0,0,4.127536231884,1.136712749616,True),(
 'data_utf8_newline',73312,212.498550724638,55648,17664,345,0,0,
 182.307246376812,7.038402457757,True),('data_dictionary',33184,
 96.185507246377,30769,2415,345,0,0,65.994202898551,3.185867895545,True),
 ('reversed',10416,30.191304347826,8001,2415,345,0,0,0.0,1.0,True),(
 'hapax_merged',10416,30.191304347826,8001,2415,345,0,0,0.0,1.0,True),(
 'hapax_removed',9424,30.4,7254,2170,310,0,0,0.208695652174,
 1.006912442396,True),('dis_merged',10416,30.191304347826,8001,2415,345,0
 ,0,0.0,1.0,True),('cap_2_overflow',10416,30.191304347826,8001,2415,345,0
 ,0,0.0,1.0,True),('cap_3_overflow',10416,30.191304347826,8001,2415,345,0
 ,0,0.0,1.0,True),('cap_5_overflow',10416,30.191304347826,8001,2415,345,0
 ,0,0.0,1.0,True)),(('first_half',4720,27.441860465116,3688,1032,172,0,0,
 -2.74944388271,0.90893259029,True),('second_half',4752,27.468208092486,
 3714,1038,173,0,0,-2.723096255341,0.909805279561,True),('even_positions'
 ,5440,31.627906976744,4236,1204,172,0,0,1.436602628918,1.047583324403,
 True),('odd_positions',5472,31.630057803468,4261,1211,173,0,0,
 1.438753455642,1.047654564343,True)),(('drop_one_hapax_type',10384,
 30.186046511628,7976,2408,344,0,0,-0.005257836198,0.999825849319,True),(
 'duplicate_hapax',11440,30.105263157895,8780,2660,380,0,0,-
 0.086041189931,0.997150133398,True)))
EXPECTED_ENTROPY_COMP=[('heptaquadragesary',30.191304347826,
 24.096892152851,4.953932123712,0.0,1.0,312.452431730708,0.0),(
 'hexaquadragesary',30.191304347826,24.096892152851,4.953932123712,0.0,
 1.0,312.452431730708,0.0),('pentaquadragesary',30.191304347826,
 24.096892152851,4.953932123712,0.0,1.0,312.452431730708,0.0),(
 'tetraquadragesary',30.191304347826,24.096892152851,4.953932123712,0.0,
 1.0,312.452431730708,0.0),('triquadragesary',30.191304347826,
 24.096892152851,4.953932123712,0.0,1.0,312.452431730708,0.0),(
 'duoquadragesary',30.191304347826,24.096892152851,4.953932123712,0.0,1.0
 ,312.452431730708,0.0),('henaquadragesary',30.191304347826,
 24.096892152851,4.953932123712,0.0,1.0,312.452431730708,0.0),(
 'quadragesary',30.191304347826,24.096892152851,4.953932123712,0.0,1.0,
 312.452431730708,0.0),('enneatriacontary',30.191304347826,
 24.096892152851,4.953932123712,0.0,1.0,312.452431730708,0.0),(
 'octatriacontary',30.191304347826,24.096892152851,4.953932123712,0.0,1.0
 ,312.452431730708,0.0),('heptatriacontary',30.191304347826,
 24.096892152851,4.953932123712,0.0,1.0,312.452431730708,0.0),(
 'hexatriacontary',30.191304347826,24.096892152851,4.953932123712,0.0,1.0
 ,312.452431730708,0.0),('pentatriacontary',30.191304347826,
 24.096892152851,4.953932123712,0.0,1.0,312.452431730708,0.0),(
 'tetratriacontary',30.191304347826,24.096892152851,4.953932123712,0.0,
 1.0,312.452431730708,0.0),('tritriacontary',30.191304347826,
 24.096892152851,4.953932123712,0.0,1.0,312.452431730708,0.0),(
 'dotriacontary',30.191304347826,24.096892152851,4.953932123712,0.0,1.0,
 312.452431730708,0.0),('hentriacontary',30.191304347826,24.096892152851,
 4.953932123712,0.0,1.0,312.452431730708,0.0),('triacontary',
 30.191304347826,24.096892152851,4.953932123712,0.0,1.0,312.452431730708,
 0.0),('enneaicosary',30.191304347826,24.096892152851,4.953932123712,0.0,
 1.0,312.452431730708,0.0),('octaicosary',30.191304347826,24.096892152851
 ,4.953932123712,0.0,1.0,312.452431730708,0.0),('heptaicosary',
 30.191304347826,24.096892152851,4.953932123712,0.0,1.0,312.452431730708,
 0.0),('hexaicosary',30.191304347826,24.096892152851,4.953932123712,0.0,
 1.0,312.452431730708,0.0),('pentaicosary',30.191304347826,
 24.096892152851,4.953932123712,0.0,1.0,312.452431730708,0.0),(
 'icositetradary',30.191304347826,24.096892152851,4.953932123712,0.0,1.0,
 312.452431730708,0.0),('icositridary',30.191304347826,24.096892152851,
 4.953932123712,0.0,1.0,312.452431730708,0.0),('icosididary',
 30.191304347826,24.096892152851,4.953932123712,0.0,1.0,312.452431730708,
 0.0),('icosihenary',30.191304347826,24.096892152851,4.953932123712,0.0,
 1.0,312.452431730708,0.0),('icosary',30.191304347826,24.096892152851,
 4.953932123712,0.0,1.0,312.452431730708,0.0),('enneadecary',
 30.191304347826,24.096892152851,4.953932123712,0.0,1.0,312.452431730708,
 0.0),('octodecary',30.191304347826,24.096892152851,4.953932123712,0.0,
 1.0,312.452431730708,0.0),('heptadecary',30.191304347826,24.096892152851
 ,4.953932123712,0.0,1.0,312.452431730708,0.0),('hexadecary',
 30.191304347826,24.096892152851,4.953932123712,0.0,1.0,312.452431730708,
 0.0),('pentadecary',37.426086956522,31.331674761547,6.141049498979,
 7.234782608696,1.239631336406,406.262264334474,93.809832603766),(
 'tetradecary',37.426086956522,31.331674761547,6.141049498979,
 7.234782608696,1.239631336406,406.262264334474,93.809832603766),(
 'tridecary',37.426086956522,31.331674761547,6.141049498979,
 7.234782608696,1.239631336406,406.262264334474,93.809832603766),(
 'duodecary',37.426086956522,31.331674761547,6.141049498979,
 7.234782608696,1.239631336406,406.262264334474,93.809832603766),(
 'undecary',37.426086956522,31.331674761547,6.141049498979,7.234782608696
 ,1.239631336406,406.262264334474,93.809832603766),('nonary',
 37.426086956522,31.331674761547,6.141049498979,7.234782608696,
 1.239631336406,406.262264334474,93.809832603766),('octonary',
 37.426086956522,31.331674761547,6.141049498979,7.234782608696,
 1.239631336406,406.262264334474,93.809832603766),('septenary',
 37.426086956522,31.331674761547,6.141049498979,7.234782608696,
 1.239631336406,406.262264334474,93.809832603766),('senary',
 44.660869565217,38.566457370243,7.328166874247,14.469565217391,
 1.479262672811,500.072096938239,187.619665207531),('quinary',
 44.660869565217,38.566457370243,7.328166874247,14.469565217391,
 1.479262672811,500.072096938239,187.619665207531),('quaternary',
 44.660869565217,38.566457370243,7.328166874247,14.469565217391,
 1.479262672811,500.072096938239,187.619665207531),('ternary',
 59.084057971014,52.98964577604,9.694791898017,28.892753623188,
 1.956989247312,687.090417064977,374.637985334269),('decimal',
 37.426086956522,31.331674761547,6.141049498979,7.234782608696,
 1.239631336406,406.262264334474,93.809832603766),('binary',
 73.553623188406,67.459210993431,12.069026648551,43.36231884058,
 2.436251920123,874.710082272508,562.257650541801),('hex',30.191304347826
 ,24.096892152851,4.953932123712,0.0,1.0,312.452431730708,0.0),('octal',
 30.191304347826,24.096892152851,4.953932123712,0.0,1.0,312.452431730708,
 0.0),('shell',66.31884057971,60.224428384736,10.881909273284,
 36.127536231884,2.196620583717,780.900249668743,468.447817938035),(
 'regex',51.895652173913,45.801239978938,8.515284249514,21.704347826087,
 1.718894009217,593.881929542005,281.429497811297),('js',51.895652173913,
 45.801239978938,8.515284249514,21.704347826087,1.718894009217,
 593.881929542005,281.429497811297),('css',51.895652173913,
 45.801239978938,8.515284249514,21.704347826087,1.718894009217,
 593.881929542005,281.429497811297),('hent',51.895652173913,
 45.801239978938,8.515284249514,21.704347826087,1.718894009217,
 593.881929542005,281.429497811297),('uesc',44.660869565217,
 38.566457370243,7.328166874247,14.469565217391,1.479262672811,
 500.072096938239,187.619665207531),('utf7',20.63768115942,
 14.543268964446,3.386328410218,-9.553623188406,0.68356374808,
 188.575345087274,-123.877086643434),('puny',14.307246376812,
 8.212834181837,2.347600706859,-15.884057971014,0.473886328725,
 106.491741558979,-205.960690171729),('pct',18.828985507246,
 12.734573312272,3.089549066401,-11.36231884058,0.623655913978,
 165.122886936332,-147.329544794376),('qp',17.460869565217,
 11.366457370243,2.865062126847,-12.730434782609,0.578341013825,
 147.383207052928,-165.06922467778),('base91',10.202898550725,
 4.10848635575,1.674139888198,-19.988405797101,0.337941628264,
 53.272701908766,-259.179729821942),('z85',10.388405797101,4.293993602127
 ,1.704578795256,-19.802898550725,0.344086021505,55.678082231939,-
 256.774349498769),('base45',12.173913043478,6.079500848504,1.99755327569
 ,-18.017391304348,0.403225806452,78.829867842484,-233.622563888224),(
 'base62',11.014492753623,4.920080558649,1.807310106577,-19.176811594203,
 0.364823348694,63.79624082265,-248.656190908058),('base58',
 11.176811594203,5.082399399228,1.833944150253,-19.014492753623,
 0.37019969278,65.900948605426,-246.551483125282),('base85',
 10.342028985507,4.247616790533,1.696969068491,-19.849275362319,
 0.342549923195,55.076737151146,-257.375694579562),('base16',
 15.768115942029,9.673703747054,2.587307099942,-14.423188405797,
 0.522273425499,125.43411160397,-187.018320126738),('base32',
 12.985507246377,6.891095051402,2.13072349407,-17.205797101449,
 0.430107526882,89.353406756368,-223.09902497434),('base64',
 10.991304347826,4.896892152851,1.803505243195,-19.2,0.364055299539,
 63.495568282253,-248.956863448455),('yenc',9.113043478261,3.018631283286
 ,1.495311309231,-21.078260869565,0.301843317972,39.141092510121,-
 273.311339220586),('xxe',10.434782608696,4.340370413721,1.71218852202,-
 19.75652173913,0.345622119816,56.279427312732,-256.173004417975),('uue',
 10.434782608696,4.340370413721,1.71218852202,-19.75652173913,
 0.345622119816,56.279427312732,-256.173004417975),('hqx',11.988405797101
 ,5.893993602127,1.967114368632,-18.202898550725,0.39708141321,
 76.42448751931,-236.027944211398),('hog',7.559420289855,1.46500809488,
 1.240385462619,-22.631884057971,0.250384024578,18.996032303543,-
 293.456399427164),('grp',7.744927536232,1.650515341257,1.270824369677,-
 22.446376811594,0.256528417819,21.401412626717,-291.051019103991),('wad'
 ,7.652173913043,1.557761718069,1.255604916148,-22.539130434783,
 0.253456221198,20.19872246513,-292.253709265578),('pak',8.765217391304,
 2.67080519633,1.438238358497,-21.426086956522,0.290322580645,
 34.631004404171,-277.821427326537),('zoo',9.089855072464,2.995442877489,
 1.491506445849,-21.101449275362,0.301075268817,38.840419969725,-
 273.612011760983),('arc',7.721739130435,1.62732693546,1.267019506295,-
 22.469565217391,0.255760368664,21.10074008632,-291.351691644388),('lha',
 7.907246376812,1.812834181837,1.297458413353,-22.284057971014,
 0.261904761905,23.506120409494,-288.946311321214),('arj',9.646376811594,
 3.55196461662,1.582823167023,-20.544927536232,0.319508448541,
 46.056560939245,-266.395870791463),('cab',8.857971014493,2.763558819518,
 1.453457812026,-21.333333333333,0.293394777266,35.833694565758,-
 276.61873716495),('rar',8.185507246377,2.091095051402,1.34311677394,-
 22.005797101449,0.271121351767,27.114190894254,-285.338240836454),('ar',
 8.579710144928,2.485297949953,1.407799451439,-21.611594202899,
 0.284178187404,32.225624080998,-280.22680764971),('cpio',23.744927536232
 ,17.650515341257,3.896180103442,-6.446376811594,0.786482334869,
 228.86546550043,-83.586966230278),('tar',237.449275362319,
 231.354863167344,38.961801034416,207.257971014493,7.864823348694,
 2999.863597796277,2687.411166065569),('7z',9.368115942029,3.273703747054
 ,1.537164806436,-20.823188405797,0.310291858679,42.448490454485,-
 270.003941276223),('zip',9.785507246377,3.691095051402,1.605652347317,-
 20.405797101449,0.324116743472,47.860596181625,-264.591835549083),(
 'zlib',7.142028985507,1.047616790533,1.171897921738,-23.049275362319,
 0.236559139785,13.583926576403,-298.868505154305),('gzip',7.420289855072
 ,1.325877660098,1.217556282325,-22.771014492754,0.245775729647,
 17.191997061163,-295.260434669544),('xz',8.347826086957,2.253413891982,
 1.369750817616,-21.84347826087,0.276497695853,29.218898677031,-
 283.233533053677),('bzip2',7.878260869565,1.783848674591,1.292702334125,
 -22.313043478261,0.260944700461,23.130279733998,-289.32215199671),('lzx'
 ,7.165217391304,1.07080519633,1.175702785121,-23.026086956522,
 0.23732718894,13.8845991168,-298.567832613908),('lznt1',7.486956521739,
 1.392544326765,1.22849526455,-22.704347826087,0.247983870968,
 18.056430614804,-294.396001115904),('lzrw',7.440579710145,1.34616751517,
 1.220885537785,-22.750724637681,0.246447772657,17.45508553401,-
 294.997346196697),('lzjb',7.440579710145,1.34616751517,1.220885537785,-
 22.750724637681,0.246447772657,17.45508553401,-294.997346196697),('lzf',
 7.0,0.905587805025,1.148593133522,-23.191304347826,0.23185483871,
 11.742307266473,-300.710124464234),('lzma',9.107246376812,3.012834181837
 ,1.494360093385,-21.084057971014,0.301651305684,39.065924375022,-
 273.386507355686),('lzo',7.185507246377,1.091095051402,1.17903204058,-
 23.005797101449,0.237999231951,14.147687589647,-298.304744141061),(
 'snappy',6.944927536232,0.850515341257,1.139556582989,-23.246376811594,
 0.230030721966,11.028209983031,-301.424221747677),('lz4',7.153623188406,
 1.059210993431,1.173800353429,-23.03768115942,0.236943164363,
 13.734262846602,-298.718168884106),('zstd',7.860869565217,1.766457370243
 ,1.289848686589,-22.330434782609,0.260368663594,22.9047753287,-
 289.547656402007),('brotli',12.594202898551,6.499790703576,
 2.066516424494,-17.597101449275,0.417146697389,84.279557637174,-
 228.172874093534),('deflate',7.730434782609,1.636022587634,
 1.268446330063,-22.460869565217,0.256048387097,21.213492288969,-
 291.238939441739),('lzss',6.915942028986,0.821529834011,1.134800503761,-
 23.275362318841,0.229070660522,10.652369307535,-301.800062423172),('lzw'
 ,7.011594202899,0.917182007924,1.150495565213,-23.179710144928,
 0.232238863287,11.892643536672,-300.559788194036),('lz77',6.915942028986
 ,0.821529834011,1.134800503761,-23.275362318841,0.229070660522,
 10.652369307535,-301.800062423172),('adaptive_huffman',7.808695652174,
 1.714283457199,1.281287743978,-22.382608695652,0.258640552995,
 22.228262112808,-290.2241696179),('elias_delta',7.75652173913,
 1.662109544156,1.272726801368,-22.434782608696,0.256912442396,
 21.551748896915,-290.900682833793),('elias_gamma',7.973913043478,
 1.879500848504,1.308397395577,-22.217391304348,0.264112903226,
 24.370553963134,-288.081877767574),('elias_omega',8.721739130435,
 2.62732693546,1.431104239655,-21.469565217391,0.288882488479,
 34.067243390927,-278.385188339781),('package_merge',6.136231884058,
 0.041819689083,1.006861972532,-24.055072463768,0.20324500768,
 0.542255136697,-311.910176594011),('package_merge_l',10.0,3.905587805025
 ,1.640847333603,-20.191304347826,0.331221198157,50.641817180295,-
 261.810614550413),('golomb',6.249275362319,0.154863167344,1.025410681521
 ,-23.942028985507,0.206989247312,2.008033771131,-310.444397959577),(
 'golomb_m',19.0,12.905587805025,3.117609933845,-11.191304347826,
 0.629320276498,167.340346921758,-145.11208480895),('tans',6.130434782609
 ,0.036022587634,1.005910756687,-24.060869565217,0.203052995392,
 0.467087001598,-311.98534472911),('tans_e',2103.0,2096.905587805025,
 345.070194256652,2072.808695652174,69.65581797235,27189.533233722814,
 26877.080801992106),('rans',6.168115942029,0.073703747054,1.012093659683
 ,-24.023188405797,0.204301075269,0.955679879742,-311.496751850965),(
 'rans_e',262.0,255.905587805025,42.990200140391,231.808695652174,
 8.677995391705,3318.200649941267,3005.748218210559),('dmc',
 7.434395982711,1.339983787736,1.219870882518,-22.756908365116,
 0.246242954496,17.374904211798,-295.07752751891),('dmc_states',14.0,
 7.905587805025,2.297186267044,-16.191304347826,0.463709677419,
 102.507830398723,-209.944601331985),('repair',7.44347826087,
 1.349066065895,1.221361145708,-22.747826086957,0.246543778802,
 17.49266960156,-294.959762129148),('repair_g_over_n',0.930434782609,-
 5.163977412366,0.152670143213,-29.260869565217,0.03081797235,-
 66.958730182359,-379.411161913067),('ctw',6.321140552721,0.226728357746,
 1.037202662126,-23.870163795105,0.209369574759,2.939873999963,-
 309.512557730745),('ppm',6.575754190294,0.48134199532,1.078980872957,-
 23.615550157532,0.217802918169,6.241322572958,-306.21110915775),(
 'ppm_escapes_per_token',1.988405797101,-4.106006397873,0.326267035029,-
 28.202898550725,0.065860215054,-53.24054552676,-365.692977257468),(
 'bwt_mtf',5.995219001292,-0.099193193682,0.983723911263,-24.196085346534
 ,0.198574362082,-1.286188873677,-313.738620604385),(
 'bwt_run_count_share',0.872832369942,-5.221579825032,0.14321846669,-
 29.318471977884,0.028910058336,-67.705632056552,-380.15806378726),(
 'lz78',8.173913043478,2.079500848504,1.341214342249,-22.017391304348,
 0.270737327189,26.963854624056,-285.488577106652),(
 'lz78_normalized_complexity',5.009399342294,-1.085012852681,
 0.821965955375,-25.181905005532,0.16592192522,-14.068822739824,-
 326.521254470532),('huffman',6.136231884058,0.041819689083,
 1.006861972532,-24.055072463768,0.20324500768,0.542255136697,-
 311.910176594011),('shannon_length',6.55652173913,0.462109544156,
 1.075825121336,-23.634782608696,0.217165898618,5.991944931387,-
 306.460486799321),('fixed_length',7.0,0.905587805025,1.148593133522,-
 23.191304347826,0.23185483871,11.742307266473,-300.710124464234),(
 'arithmetic_ideal',6.094412194975,0.0,1.0,-24.096892152851,
 0.201859850928,0.0,-312.452431730708),('arithmetic_terminated',
 6.100209296424,0.005797101449,1.000951215846,-24.091095051402,
 0.202051863217,0.075168135099,-312.377263595609),(
 'adaptive_arithmetic_alpha_0p5',6.587809158422,0.493396963447,
 1.080958909188,-23.603495189404,0.218202204268,6.397633357022,-
 306.054798373686),('simple_good_turing',5.479451949812,-0.614960245162,
 0.899094412145,-24.711852398014,0.181491064006,-7.973884051098,-
 320.426315781806),('simple_good_turing_full',6.334715252155,
 0.240303057181,1.039430063063,-23.856589095671,0.20981919758,
 3.11589038504,-309.336541345668),('stupid_backoff',5.902896054262,-
 0.191516140712,0.968575125117,-24.288408293564,0.195516430369,-
 2.483294671434,-314.935726402142),('katz_backoff',6.282128679702,
 0.187716484727,1.030801409344,-23.909175668124,0.208077418827,
 2.434026419547,-310.018405311161),('jelinek_mercer',6.198838909834,
 0.10442671486,1.017134829663,-23.992465437992,0.20531868509,
 1.354049343317,-311.098382387391),('kneser_ney',6.094412194975,0.0,1.0,-
 24.096892152851,0.201859850928,0.0,-312.452431730708),(
 'modified_kneser_ney',6.265009944196,0.170597749221,1.027992486193,-
 23.926294403631,0.207510410018,2.212056279032,-310.240375451676),(
 'witten_bell',5.65964805741,-0.434764137565,0.928661842413,-
 24.531656290416,0.187459541072,-5.637370626456,-318.089802357164),(
 'witten_bell_full',6.448976863441,0.354564668466,1.058178649084,-
 23.742327484386,0.213603784359,4.59746394536,-307.854967785348),('perks'
 ,5.905479458343,-0.188932736632,0.968999022287,-24.285824889483,
 0.195601998188,-2.449796953884,-314.902228684592),('laplace',
 6.162242905236,0.067830710261,1.011129984007,-24.02906144259,
 0.20410654784,0.879527128755,-311.572904601952),('jeffreys',
 6.05500323737,-0.039408957605,0.993533591699,-24.136301110456,
 0.200554542712,-0.510996379014,-312.963428109722),('wolpert_wolf',
 5.921380028721,-0.173032166254,0.971608063138,-24.269924319105,
 0.196128658785,-2.243622155531,-314.696053886239),('nsb',6.300156794114,
 0.205744599139,1.03375954769,-23.891147553712,0.208674548192,
 2.667788024644,-309.784643706064),('miller_madow',6.305589295163,
 0.211177100188,1.034650938176,-23.885715052663,0.208854484143,
 2.738228567446,-309.714203163262),('panzeri_treves',6.32522469295,
 0.230812497976,1.037872807187,-23.866079654876,0.209504850141,
 2.992831017745,-309.459600712963),('grassberger',6.406790417371,
 0.312378222396,1.051256497329,-23.784513930455,0.212206479838,
 4.050453252991,-308.401978477717),('hausser_strimmer',6.323958307088,
 0.229546112113,1.0376650126,-23.867346040738,0.209462904757,
 2.976410421277,-309.47602130943),('chao_shen',6.41052033967,
 0.316108144696,1.051868520635,-23.780784008156,0.212330022771,
 4.098817302812,-308.353614427896),('basharin_sd',0.07712179425,-
 6.017290400725,0.012654509046,-30.114182553576,0.00255443731,-
 78.023215865776,-390.475647596484),('jackknife_entropy',6.397669862029,
 0.303257667055,1.049759953438,-23.793634485797,0.211904387711,
 3.932191542013,-308.520240188695),('simpson',0.021802142407,-
 6.072610052568,0.003577398724,-30.169502205419,0.000722133173,-
 78.740518314207,-391.192950044915),('gini_simpson',0.978197857593,-
 5.116214337382,0.160507334637,-29.213106490233,0.032399986643,-
 66.339410112737,-378.791841843445),('renyi_2',5.519386280086,-
 0.575025914889,0.90564702608,-24.67191806774,0.182813773678,-
 7.45607542564,-319.908507156348),('berger_parker',0.075362318841,-
 6.019049876134,0.012365805992,-30.115942028986,0.002496159754,-
 78.046030109487,-390.498461840194)]
EXPECTED_RICHNESS_COMP=[('chao1',128.630434782609,60.302093724393,
 1.88253414016,-1225993510.4842174,1.04919e-07),('chao1_bc',
 126.791666666667,58.463325608451,1.855623372425,-1225993512.3229854,
 1.0342e-07),('zelterman',139.4711885299,71.142847471685,2.041190908046,-
 1225993499.6434636,1.13762e-07),('chao_bunge10',145.63350167246,
 77.305160614245,2.131377689214,-1225993493.4811504,1.18788e-07),(
 'chao_lee',158.392302712775,90.06396165456,2.31810549268,-
 1225993480.7223494,1.29195e-07),('efron_thisted10',127.0,58.671658941785
 ,1.858672375666,-1225993512.1146522,1.03589e-07),('good_toulmin10',127.0
 ,58.671658941785,1.858672375666,-1225993512.1146522,1.03589e-07),(
 'jackknife1',136.898550724638,68.570209666422,2.003539799217,-
 1225993502.2161014,1.11663e-07),('jackknife2',148.895458375463,
 80.567117317248,2.179117128698,-1225993490.2191937,1.21449e-07),(
 'bootstrap',118.865007843543,50.536666785328,1.739615011907,-
 1225993520.2496443,9.6954e-08),('good_turing_v_over_c',113.516129032258,
 45.187787974043,1.661333017518,-1225993525.5985231,9.2591e-08),(
 'margalef',17.284030511624,-51.044310546591,0.252955512221,-
 1225993621.8306217,1.4098e-08),('menhinick',5.491495400993,-
 62.836845657222,0.080369218921,-1225993633.6231568,4.479e-09),('ttr',
 0.295652173913,-68.032688884302,0.004326933295,-1225993638.819,2.41e-10)
 ]
EXPECTED_SHARES=((0.343137254902,0.225490196078,0.656862745098,
 0.101449275362,0.133333333333))
EXPECTED_SPECTRUM=[(1,35,0.343137254902,0.101449275362,0.343137254902,
 0.101449275362,0.140335650918,0.140335650918,0.101449275362,
 0.101449275362,30.191304347826,199.514285714286),(2,23,0.225490196078,
 0.133333333333,0.56862745098,0.234782608696,0.162563176758,
 0.302898827676,0.133333333333,0.234782608696,30.191304347826,
 170.826086956522),(3,15,0.147058823529,0.130434782609,0.71568627451,
 0.365217391304,0.14650961866,0.449408446336,0.130434782609,
 0.365217391304,30.191304347826,141.866666666667),(4,7,0.06862745098,
 0.08115942029,0.78431372549,0.446376811594,0.085634477058,0.535042923395
 ,0.08115942029,0.446376811594,30.191304347826,104.571428571429),(5,6,
 0.058823529412,0.086956521739,0.843137254902,0.533333333333,
 0.087157878845,0.622200802239,0.086956521739,0.533333333333,
 30.191304347826,111.666666666667),(6,3,0.029411764706,0.052173913043,
 0.872549019608,0.585507246377,0.050042904854,0.672243707093,
 0.052173913043,0.585507246377,30.191304347826,156.333333333333),(7,5,
 0.049019607843,0.101449275362,0.921568627451,0.686956521739,
 0.093603642413,0.765847349506,0.101449275362,0.686956521739,
 30.191304347826,79.0),(8,2,0.019607843137,0.046376811594,0.941176470588,
 0.733333333333,0.041324260126,0.807171609632,0.046376811594,
 0.733333333333,30.191304347826,44.0),(9,0,0.0,0.0,0.941176470588,
 0.733333333333,0.0,0.807171609632,0.0,0.733333333333,0.0,0.0),(10,1,
 0.009803921569,0.028985507246,0.950980392157,0.76231884058,
 0.024296547054,0.831468156686,0.028985507246,0.76231884058,
 30.191304347826,160.0),('gt10',5,0.049019607843,0.23768115942,1.0,1.0,
 0.168531843314,1.0,0.23768115942,1.0,30.191304347826,66.0)]
EXPECTED_ELIGIBLE=(44,(0.079838481621,0.072625270942,0.05201909431,
 0.203679978193),(-0.005257836198,-0.005257836198,-0.005257836198,-
 0.005257836198),[(0,[]),(0,[]),(0,[]),(0,[]),(38,['COLUMN','ValueError',
 'abs','add_argument','args','basename','count','dict','digest','digests'
 ,'fail_mm','fieldnames','handle','header','high','int','len','line',
 'list','low','match','ordered','os','parser','paths','rank','raw',
 'reader','seed_label','seen','self_test','sorted','summarize','sys','t',
 'thresholds','warn_mm','worst']),(6,['float','path','print','stats',
 'str','values'])],[('path',26,3.730012833524,784.973913043478,
 0.203679978193,-0.005257836198),('values',18,4.260527550223,
 543.44347826087,0.145087089483,-0.005257836198),('stats',15,
 4.523561956057,452.869565217391,0.111725955204,-0.005257836198),('str',
 12,4.845490050944,362.295652173913,0.127013970492,-0.005257836198),(
 'float',11,4.971020933028,332.104347826087,0.132048945587,-
 0.005257836198),('print',10,5.108524456778,301.913043478261,
 0.137053861129,-0.005257836198),('ordered',8,5.430452551666,
 241.530434782609,0.05201909431,-0.005257836198),('os',8,5.430452551666,
 241.530434782609,0.05201909431,-0.005257836198),('digest',7,
 5.623097629608,211.339130434783,0.057216362233,-0.005257836198),(
 'fail_mm',7,5.623097629608,211.339130434783,0.057216362233,-
 0.005257836198)],[('abs',3,6.845490050944,90.573913043478,0.077701500127
 ,-0.005257836198),('count',3,6.845490050944,90.573913043478,
 0.077701500127,-0.005257836198),('dict',3,6.845490050944,90.573913043478
 ,0.077701500127,-0.005257836198),('digests',3,6.845490050944,
 90.573913043478,0.077701500127,-0.005257836198),('fieldnames',3,
 6.845490050944,90.573913043478,0.077701500127,-0.005257836198),('header'
 ,3,6.845490050944,90.573913043478,0.077701500127,-0.005257836198),(
 'high',3,6.845490050944,90.573913043478,0.077701500127,-0.005257836198),
 ('line',3,6.845490050944,90.573913043478,0.077701500127,-0.005257836198)
 ,('match',3,6.845490050944,90.573913043478,0.077701500127,-
 0.005257836198),('raw',3,6.845490050944,90.573913043478,0.077701500127,-
 0.005257836198)],[('COLUMN',6,0.017391304348,5.845490050944,
 0.070465825179,0.016680968285,6,0,181.147826086957,0.017391304348,
 6.094771183398,30.186046511628,0.000358988424,1.00005890452,-
 0.005257836198,0.999825849319,6.07350680811,30.253687315634,-
 0.020905386865,0.99656974517,0.062382967808,1.002066256134),(
 'ValueError',4,0.011594202899,6.430452551666,0.051678261518,
 0.012233496723,4,0,120.765217391304,0.011594202899,6.092867049584,
 30.186046511628,-0.00154514539,0.999746465231,-0.005257836198,
 0.999825849319,6.073645749967,30.263929618768,-0.020766445007,
 0.996592543408,0.072625270942,1.002405502926),('abs',3,0.008695652174,
 6.845490050944,0.041260279377,0.009767307911,3,0,90.573913043478,
 0.008695652174,6.091441976922,30.186046511628,-0.002970218052,
 0.999512632563,-0.005257836198,0.999825849319,6.07522375595,
 30.269005847953,-0.019188439025,0.996851470099,0.077701500127,
 1.002573638397),('add_argument',4,0.011594202899,6.430452551666,
 0.051678261518,0.012233496723,4,0,120.765217391304,0.011594202899,
 6.092867049584,30.186046511628,-0.00154514539,0.999746465231,-
 0.005257836198,0.999825849319,6.073645749967,30.263929618768,-
 0.020766445007,0.996592543408,0.072625270942,1.002405502926),('args',5,
 0.014492753623,6.108524456778,0.061363862385,0.014526313141,5,0,
 150.95652173913,0.014492753623,6.093926723935,30.186046511628,-
 0.00048547104,0.999920341614,-0.005257836198,0.999825849319,
 6.073143046185,30.258823529412,-0.02126914879,0.996510057392,
 0.067519181586,1.002236378422),('basename',5,0.014492753623,
 6.108524456778,0.061363862385,0.014526313141,5,0,150.95652173913,
 0.014492753623,6.093926723935,30.186046511628,-0.00048547104,
 0.999920341614,-0.005257836198,0.999825849319,6.073143046185,
 30.258823529412,-0.02126914879,0.996510057392,0.067519181586,
 1.002236378422),('count',3,0.008695652174,6.845490050944,0.041260279377,
 0.009767307911,3,0,90.573913043478,0.008695652174,6.091441976922,
 30.186046511628,-0.002970218052,0.999512632563,-0.005257836198,
 0.999825849319,6.07522375595,30.269005847953,-0.019188439025,
 0.996851470099,0.077701500127,1.002573638397),('dict',3,0.008695652174,
 6.845490050944,0.041260279377,0.009767307911,3,0,90.573913043478,
 0.008695652174,6.091441976922,30.186046511628,-0.002970218052,
 0.999512632563,-0.005257836198,0.999825849319,6.07522375595,
 30.269005847953,-0.019188439025,0.996851470099,0.077701500127,
 1.002573638397),('digest',7,0.020289855072,5.623097629608,0.079082434423
 ,0.018720728483,7,0,211.339130434783,0.020289855072,6.095473436073,
 30.186046511628,0.001061241099,1.000174133463,-0.005257836198,
 0.999825849319,6.074600032128,30.248520710059,-0.019812162846,
 0.996749126542,0.057216362233,1.001895127205),('digests',3,
 0.008695652174,6.845490050944,0.041260279377,0.009767307911,3,0,
 90.573913043478,0.008695652174,6.091441976922,30.186046511628,-
 0.002970218052,0.999512632563,-0.005257836198,0.999825849319,
 6.07522375595,30.269005847953,-0.019188439025,0.996851470099,
 0.077701500127,1.002573638397),('fail_mm',7,0.020289855072,
 5.623097629608,0.079082434423,0.018720728483,7,0,211.339130434783,
 0.020289855072,6.095473436073,30.186046511628,0.001061241099,
 1.000174133463,-0.005257836198,0.999825849319,6.074600032128,
 30.248520710059,-0.019812162846,0.996749126542,0.057216362233,
 1.001895127205),('fieldnames',3,0.008695652174,6.845490050944,
 0.041260279377,0.009767307911,3,0,90.573913043478,0.008695652174,
 6.091441976922,30.186046511628,-0.002970218052,0.999512632563,-
 0.005257836198,0.999825849319,6.07522375595,30.269005847953,-
 0.019188439025,0.996851470099,0.077701500127,1.002573638397),('float',11
 ,0.031884057971,4.971020933028,0.109861277063,0.026006826341,11,0,
 332.104347826087,0.031884057971,6.097487265742,30.186046511628,
 0.003075070768,1.000504572167,-0.005257836198,0.999825849319,
 6.084661851596,30.323353293413,-0.009750343379,0.998400117507,
 0.132048945587,1.004373740997),('handle',4,0.011594202899,6.430452551666
 ,0.051678261518,0.012233496723,4,0,120.765217391304,0.011594202899,
 6.092867049584,30.186046511628,-0.00154514539,0.999746465231,-
 0.005257836198,0.999825849319,6.073645749967,30.263929618768,-
 0.020766445007,0.996592543408,0.072625270942,1.002405502926),('header',3
 ,0.008695652174,6.845490050944,0.041260279377,0.009767307911,3,0,
 90.573913043478,0.008695652174,6.091441976922,30.186046511628,-
 0.002970218052,0.999512632563,-0.005257836198,0.999825849319,
 6.07522375595,30.269005847953,-0.019188439025,0.996851470099,
 0.077701500127,1.002573638397),('high',3,0.008695652174,6.845490050944,
 0.041260279377,0.009767307911,3,0,90.573913043478,0.008695652174,
 6.091441976922,30.186046511628,-0.002970218052,0.999512632563,-
 0.005257836198,0.999825849319,6.07522375595,30.269005847953,-
 0.019188439025,0.996851470099,0.077701500127,1.002573638397),('int',4,
 0.011594202899,6.430452551666,0.051678261518,0.012233496723,4,0,
 120.765217391304,0.011594202899,6.092867049584,30.186046511628,-
 0.00154514539,0.999746465231,-0.005257836198,0.999825849319,
 6.073645749967,30.263929618768,-0.020766445007,0.996592543408,
 0.072625270942,1.002405502926),('len',4,0.011594202899,6.430452551666,
 0.051678261518,0.012233496723,4,0,120.765217391304,0.011594202899,
 6.092867049584,30.186046511628,-0.00154514539,0.999746465231,-
 0.005257836198,0.999825849319,6.073645749967,30.263929618768,-
 0.020766445007,0.996592543408,0.072625270942,1.002405502926),('line',3,
 0.008695652174,6.845490050944,0.041260279377,0.009767307911,3,0,
 90.573913043478,0.008695652174,6.091441976922,30.186046511628,-
 0.002970218052,0.999512632563,-0.005257836198,0.999825849319,
 6.07522375595,30.269005847953,-0.019188439025,0.996851470099,
 0.077701500127,1.002573638397),('list',7,0.020289855072,5.623097629608,
 0.079082434423,0.018720728483,7,0,211.339130434783,0.020289855072,
 6.095473436073,30.186046511628,0.001061241099,1.000174133463,-
 0.005257836198,0.999825849319,6.074600032128,30.248520710059,-
 0.019812162846,0.996749126542,0.057216362233,1.001895127205),('low',5,
 0.014492753623,6.108524456778,0.061363862385,0.014526313141,5,0,
 150.95652173913,0.014492753623,6.093926723935,30.186046511628,-
 0.00048547104,0.999920341614,-0.005257836198,0.999825849319,
 6.073143046185,30.258823529412,-0.02126914879,0.996510057392,
 0.067519181586,1.002236378422),('match',3,0.008695652174,6.845490050944,
 0.041260279377,0.009767307911,3,0,90.573913043478,0.008695652174,
 6.091441976922,30.186046511628,-0.002970218052,0.999512632563,-
 0.005257836198,0.999825849319,6.07522375595,30.269005847953,-
 0.019188439025,0.996851470099,0.077701500127,1.002573638397),('ordered',
 8,0.023188405797,5.430452551666,0.087283544936,0.020662130063,8,0,
 241.530434782609,0.023188405797,6.096074616584,30.186046511628,
 0.001662421609,1.000272778006,-0.005257836198,0.999825849319,
 6.076326077745,30.243323442137,-0.01808611723,0.997032344277,
 0.05201909431,1.001722982674),('os',8,0.023188405797,5.430452551666,
 0.087283544936,0.020662130063,8,0,241.530434782609,0.023188405797,
 6.096074616584,30.186046511628,0.001662421609,1.000272778006,-
 0.005257836198,0.999825849319,6.076326077745,30.243323442137,-
 0.01808611723,0.997032344277,0.05201909431,1.001722982674),('parser',6,
 0.017391304348,5.845490050944,0.070465825179,0.016680968285,6,0,
 181.147826086957,0.017391304348,6.094771183398,30.186046511628,
 0.000358988424,1.00005890452,-0.005257836198,0.999825849319,
 6.07350680811,30.253687315634,-0.020905386865,0.99656974517,
 0.062382967808,1.002066256134),('path',26,0.075362318841,3.730012833524,
 0.194845347404,0.046124615048,26,0,784.973913043478,0.075362318841,
 6.101209826996,30.186046511628,0.006797632021,1.001115387638,-
 0.005257836198,0.999825849319,6.174081922897,30.394984326019,
 0.079669727923,1.013072586063,0.203679978193,1.006746312642),('paths',5,
 0.014492753623,6.108524456778,0.061363862385,0.014526313141,5,0,
 150.95652173913,0.014492753623,6.093926723935,30.186046511628,-
 0.00048547104,0.999920341614,-0.005257836198,0.999825849319,
 6.073143046185,30.258823529412,-0.02126914879,0.996510057392,
 0.067519181586,1.002236378422),('print',10,0.028985507246,5.108524456778
 ,0.102636502146,0.024296547054,10,0,301.913043478261,0.028985507246,
 6.097067175858,30.186046511628,0.002654980883,1.00043564183,-
 0.005257836198,0.999825849319,6.081406413377,30.328358208955,-
 0.013005781598,0.997865949794,0.137053861129,1.00453951441),('rank',5,
 0.014492753623,6.108524456778,0.061363862385,0.014526313141,5,0,
 150.95652173913,0.014492753623,6.093926723935,30.186046511628,-
 0.00048547104,0.999920341614,-0.005257836198,0.999825849319,
 6.073143046185,30.258823529412,-0.02126914879,0.996510057392,
 0.067519181586,1.002236378422),('raw',3,0.008695652174,6.845490050944,
 0.041260279377,0.009767307911,3,0,90.573913043478,0.008695652174,
 6.091441976922,30.186046511628,-0.002970218052,0.999512632563,-
 0.005257836198,0.999825849319,6.07522375595,30.269005847953,-
 0.019188439025,0.996851470099,0.077701500127,1.002573638397),('reader',5
 ,0.014492753623,6.108524456778,0.061363862385,0.014526313141,5,0,
 150.95652173913,0.014492753623,6.093926723935,30.186046511628,-
 0.00048547104,0.999920341614,-0.005257836198,0.999825849319,
 6.073143046185,30.258823529412,-0.02126914879,0.996510057392,
 0.067519181586,1.002236378422),('seed_label',4,0.011594202899,
 6.430452551666,0.051678261518,0.012233496723,4,0,120.765217391304,
 0.011594202899,6.092867049584,30.186046511628,-0.00154514539,
 0.999746465231,-0.005257836198,0.999825849319,6.073645749967,
 30.263929618768,-0.020766445007,0.996592543408,0.072625270942,
 1.002405502926),('seen',4,0.011594202899,6.430452551666,0.051678261518,
 0.012233496723,4,0,120.765217391304,0.011594202899,6.092867049584,
 30.186046511628,-0.00154514539,0.999746465231,-0.005257836198,
 0.999825849319,6.073645749967,30.263929618768,-0.020766445007,
 0.996592543408,0.072625270942,1.002405502926),('self_test',3,
 0.008695652174,6.845490050944,0.041260279377,0.009767307911,3,0,
 90.573913043478,0.008695652174,6.091441976922,30.186046511628,-
 0.002970218052,0.999512632563,-0.005257836198,0.999825849319,
 6.07522375595,30.269005847953,-0.019188439025,0.996851470099,
 0.077701500127,1.002573638397),('sorted',3,0.008695652174,6.845490050944
 ,0.041260279377,0.009767307911,3,0,90.573913043478,0.008695652174,
 6.091441976922,30.186046511628,-0.002970218052,0.999512632563,-
 0.005257836198,0.999825849319,6.07522375595,30.269005847953,-
 0.019188439025,0.996851470099,0.077701500127,1.002573638397),('stats',15
 ,0.04347826087,4.523561956057,0.136325835475,0.032271628583,15,0,
 452.869565217391,0.04347826087,6.09884169356,30.186046511628,
 0.004429498585,1.000726813094,-0.005257836198,0.999825849319,
 6.101684141142,30.30303030303,0.007271946167,1.001193215348,
 0.111725955204,1.003700600475),('str',12,0.034782608696,4.845490050944,
 0.116822183208,0.027654641496,12,0,362.295652173913,0.034782608696,
 6.097869054543,30.186046511628,0.003456859568,1.000567217881,-
 0.005257836198,0.999825849319,6.088344213769,30.318318318318,-
 0.006067981206,0.999004336922,0.127013970492,1.004206971949),(
 'summarize',3,0.008695652174,6.845490050944,0.041260279377,
 0.009767307911,3,0,90.573913043478,0.008695652174,6.091441976922,
 30.186046511628,-0.002970218052,0.999512632563,-0.005257836198,
 0.999825849319,6.07522375595,30.269005847953,-0.019188439025,
 0.996851470099,0.077701500127,1.002573638397),('sys',3,0.008695652174,
 6.845490050944,0.041260279377,0.009767307911,3,0,90.573913043478,
 0.008695652174,6.091441976922,30.186046511628,-0.002970218052,
 0.999512632563,-0.005257836198,0.999825849319,6.07522375595,
 30.269005847953,-0.019188439025,0.996851470099,0.077701500127,
 1.002573638397),('t',7,0.020289855072,5.623097629608,0.079082434423,
 0.018720728483,7,0,211.339130434783,0.020289855072,6.095473436073,
 30.186046511628,0.001061241099,1.000174133463,-0.005257836198,
 0.999825849319,6.074600032128,30.248520710059,-0.019812162846,
 0.996749126542,0.057216362233,1.001895127205),('thresholds',7,
 0.020289855072,5.623097629608,0.079082434423,0.018720728483,7,0,
 211.339130434783,0.020289855072,6.095473436073,30.186046511628,
 0.001061241099,1.000174133463,-0.005257836198,0.999825849319,
 6.074600032128,30.248520710059,-0.019812162846,0.996749126542,
 0.057216362233,1.001895127205),('values',18,0.052173913043,
 4.260527550223,0.15407857352,0.036474131846,18,0,543.44347826087,
 0.052173913043,6.099630622918,30.186046511628,0.005218427944,
 1.000856264358,-0.005257836198,0.999825849319,6.118054247417,
 30.336391437309,0.023642052443,1.003879299871,0.145087089483,
 1.004805591962),('warn_mm',3,0.008695652174,6.845490050944,
 0.041260279377,0.009767307911,3,0,90.573913043478,0.008695652174,
 6.091441976922,30.186046511628,-0.002970218052,0.999512632563,-
 0.005257836198,0.999825849319,6.07522375595,30.269005847953,-
 0.019188439025,0.996851470099,0.077701500127,1.002573638397),('worst',6,
 0.017391304348,5.845490050944,0.070465825179,0.016680968285,6,0,
 181.147826086957,0.017391304348,6.094771183398,30.186046511628,
 0.000358988424,1.00005890452,-0.005257836198,0.999825849319,
 6.07350680811,30.253687315634,-0.020905386865,0.99656974517,
 0.062382967808,1.002066256134)])
EXPECTED_SUMMARY=[0.295652173913,3.382352941176,2.0,3.741772982411]
EXPECTED_BANDS={'above_mean':['COLUMN','ValueError','add_argument','args'
 ,'basename','digest','fail_mm','float','handle','int','len','list','low'
 ,'ordered','os','parser','path','paths','print','rank','reader',
 'seed_label','seen','stats','str','t','thresholds','values','worst'],
 'at_mean':[],'below_mean':['ArgumentParser','DictReader','OSError',
 '__doc__','__file__','__name__','abs','abspath','action','append',
 'argparse','argv','ceil','chunk','count','csv','default','default_paths'
 ,'description','dict','digests','dirname','encoding','exc','exit',
 'fieldnames','file','file_digest','floor','format','get','glob','group',
 'hashlib','header','help','here','hexdigest','high','items','iter',
 'join','line','main','match','math','max','md5','nargs','newline','open'
 ,'parse_args','pattern','pct','percentile','raw','re','read',
 'read_closure','report','row','search','self_test','sorted','stderr',
 'strip','sum','summarize','sys','type','update','v','warn_mm']}
EXPECTED_BAND_COUNTS={'above_mean':29,'at_mean':0,'below_mean':73}
EXPECTED_TOP_SHARES=[0.075362318841,0.23768115942,0.353623188406]
EXPECTED_TOP10=[(1,'path',26),(2,'values',18),(3,'stats',15),(4,'str',12)
 ,(5,'float',11),(6,'print',10),(7,'ordered',8),(8,'os',8),(9,'digest',7)
 ,(10,'fail_mm',7)]
EXPECTED_BOTTOM10=[(1,'ArgumentParser',1),(2,'DictReader',1),(3,'OSError'
 ,1),(4,'__doc__',1),(5,'__file__',1),(6,'__name__',1),(7,'abspath',1),(8
 ,'action',1),(9,'append',1),(10,'argparse',1)]
EXPECTED_FOF={1:35,2:23,3:15,4:7,5:6,6:3,7:5,8:2,10:1,11:1,12:1,15:1,18:1
 ,26:1}
EXPECTED_FIRST10=['COLUMN','percentile','values','list','float','pct',
 'float','float','values','ValueError']
EXPECTED_LAST10=['ValueError','print','exc','file','stderr','sys',
 '__name__','exit','sys','main']
EXPECTED_SHA256=(
 "8be901ba155e4de52dcae184d6c3db4b640894330599a14b61b982332f1ed7db")
EXPECTED_DOC_ANCHORS=[]
EXPECTED_DOC_OCCURRENCES=0
