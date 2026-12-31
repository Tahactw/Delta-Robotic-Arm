"""Pinned EXPECTED tables and comparator core segment for #9946 identifier-heptaquadragesary-escape
(scripts/config_check.py); split from the test module so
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
EXPECTED_TOTAL=542
EXPECTED_DISTINCT=132
EXPECTED_MAX_FREQUENCY=27
EXPECTED_MAX_SORTED=['report']
EXPECTED_MIN_FREQUENCY=1
EXPECTED_MIN_SORTED=['ArgumentParser','Exception','I','Match','OSError',
 'ValueError','__doc__','__file__','__name__','abs','argparse','bool',
 'dataclass','default_factory','description','encoding','ensure_ascii',
 'exit','field','fromstring','indent','isfinite','len','math',
 'parse_args','resolve','search','splitlines','strict','strip','sys']
EXPECTED_PLUGIN=(4.50586716263,6.50059221043,1.956873244919,
 90.54682884061,0.922803593934,0.077196406066,0.376934759957)
EXPECTED_HEPTAQUADRAGESARY=((18336,33.830258302583,8.0,27.329666092153,
 5.204180974205,0.192153194702,14812.679021946868,14000,4336,
 0.76352530541,0.23647469459,542,542,0,0,1,2,0,542,1.0,1.0,0.0,(0.0,0.0,0
 ,0,0.0),(0.0,0.0,0,0,0.0),(8.0,8.0,8,8,0.0),(),(),(),(('literal',542,1.0
 ),),(('header',216,0.011780104712),('header_crlf',16,0.000872600349),(
 'x_marker_chars',4336,0.23647469459),('heptaquadragesary_digit_chars',
 8672,0.47294938918),('backslash_chars',4336,0.23647469459),(
 'hexaquadragesary_digit_chars',0,0.0),('x_chars',0,0.0),(
 'octal_digit_chars',0,0.0),('hex_digit_chars',0,0.0),('other_body_chars'
 ,0,0.0),('line_crlfs',528,0.028795811518),('final_crlf',16,
 0.000872600349),('footer',200,0.010907504363),('footer_crlf',16,
 0.000872600349)),(8,64,64),(1,2,0),(542,1,542),(('report',27),('float',
 22),('str',21),('text',19),('add',17),('int',14),('group',11),(
 'ParseError',9),('Path',9),('args',9)),(('ArgumentParser',1),(
 'Exception',1),('I',1),('Match',1),('OSError',1),('ValueError',1),(
 '__doc__',1),('__file__',1),('__name__',1),('abs',1)),(True,542,18336,0)
 ,(('fixed_length',4336.0,-14000.0,0.23647469459),('stored',4344.0,-
 13992.0,0.236910994764),('byte_8n',4336.0,-14000.0,0.23647469459)),((
 'ml_2',0,0.0),('ml_3',0,0.0),('ml_4_6',0,0.0),('ml_7_12',0,0.0),(
 'ml_13_32',0,0.0),('ml_33_plus',0,0.0)),(('of_1',0,0.0),('of_2',0,0.0),(
 'of_3_4',0,0.0),('of_5_8',0,0.0),('of_9_32',0,0.0),('of_33_plus',0,0.0))
 ,(('entry',1,1.0),('header_block',2,2.0),('extra_block',0,0.0),('token',
 542,1.0),('literal',542,1.0),('rep_match',0,0.0),('explicit_match',0,0.0
 ),('match',0,0.0),('covered',542,1.0)),(64,64,0,29),((0,542,
 'icosididary','wlit',542,232,4336,0,542),),(216,14000,264,88,0,33,4336,
 542,14000,0.76352530541,2292,1,0,1,11,4336,0,264,0,2292,(73,68,69,78,84,
 73,70,73,69,82,83),1,(('header',29),('data_bytes',542),('lines',34),(
 'encoded_chars',2168),('line_breaks',33),('escape_count',542),(
 'text_bytes',2292),('x_marker_count',542),(
 'heptaquadragesary_digit_count',1084),('backslase_count',542),(
 'hexaquadragesary_digit_count',0),('x_count',0),('octal_digit_count',0),
 ('first_escape_pos',0),('max_line_len',64),('mean_line_len',
 63.764705882353),('hex_digit_count',0),('digit_distribution',(177,215,
 197,11,4,11,13,15,12,10,4,12,25,13,5,12,19,22,13,5,18,23,12,7,10,12,12,9
 ,29,10,6,11,18,10,8,12,9,6,7,10,6,3,6,10,9,8,8)),('other_body_chars',0),
 ('body_chars',2168),('total_digit_count',1084)),542,575,575,33,2,0,(
 '-----BEGIN IDENTIFIERS-----','IDENTIFIERS',64,'primary',64,542,34,29,
 2168,33,0,2292,2168,34,542,27,27,2292,64,'wlit',29,0),((73,68,69,78,84,
 73,70,73,69,82,83),(45,45,45,45,45,66,69,71,73,78),(54,52),(45,45,45,45,
 45,66,69,71,73,78,32,73,68,69,78,84,73,70,73,69,82,83,45,45,45,45,45),(
 45,45,45,45,45,69,78,68,32,73,68,69,78,84,73,70,73,69,82,83,45,45,45,45,
 45),(45,45,45,45,45,69,78,68)),(34,2168,33,2168),((45,45,45,45,45,69,78,
 68,32,73,68,69,78,84,73,70,73,69,82,83,45,45,45,45,45,13,10),(73,68,69,
 78,84,73,70,73,69,82,83)),('-----BEGIN',),11,64,29,0,'IDENTIFIERS',(0,11
 ,0))),(('heptaquadragesary',18336.0,0.0,1.0,0.0,1.0),('hexaquadragesary'
 ,18336.0,0.0,1.0,0.0,1.0),('pentaquadragesary',18336.0,0.0,1.0,0.0,1.0),
 ('tetraquadragesary',18336.0,0.0,1.0,0.0,1.0),('triquadragesary',18336.0
 ,0.0,1.0,0.0,1.0),('duoquadragesary',18336.0,0.0,1.0,0.0,1.0),(
 'henaquadragesary',18336.0,0.0,1.0,0.0,1.0),('quadragesary',18336.0,0.0,
 1.0,0.0,1.0),('enneatriacontary',18336.0,0.0,1.0,0.0,1.0),(
 'octatriacontary',18336.0,0.0,1.0,0.0,1.0),('heptatriacontary',18336.0,
 0.0,1.0,0.0,1.0),('hexatriacontary',18336.0,0.0,1.0,0.0,1.0),(
 'pentatriacontary',18336.0,0.0,1.0,0.0,1.0),('tetratriacontary',18336.0,
 0.0,1.0,0.0,1.0),('tritriacontary',18336.0,0.0,1.0,0.0,1.0),(
 'dotriacontary',18336.0,0.0,1.0,0.0,1.0),('hentriacontary',18336.0,0.0,
 1.0,0.0,1.0),('triacontary',18336.0,0.0,1.0,0.0,1.0),('enneaicosary',
 18336.0,0.0,1.0,0.0,1.0),('octaicosary',18336.0,0.0,1.0,0.0,1.0),(
 'heptaicosary',18336.0,0.0,1.0,0.0,1.0),('hexaicosary',18336.0,0.0,1.0,
 0.0,1.0),('pentaicosary',18336.0,0.0,1.0,0.0,1.0),('icositetradary',
 18336.0,0.0,1.0,0.0,1.0),('icositridary',18336.0,0.0,1.0,0.0,1.0),(
 'icosididary',18336.0,0.0,1.0,0.0,1.0),('icosihenary',18336.0,0.0,1.0,
 0.0,1.0),('icosary',18336.0,0.0,1.0,0.0,1.0),('enneadecary',18336.0,0.0,
 1.0,0.0,1.0),('octodecary',18336.0,0.0,1.0,0.0,1.0),('heptadecary',
 18336.0,0.0,1.0,0.0,1.0),('hexadecary',18336.0,0.0,1.0,0.0,1.0),(
 'pentadecary',22816.0,-4480.0,0.803646563815,4480.0,1.244328097731),(
 'tetradecary',22816.0,-4480.0,0.803646563815,4480.0,1.244328097731),(
 'tridecary',22816.0,-4480.0,0.803646563815,4480.0,1.244328097731),(
 'duodecary',22816.0,-4480.0,0.803646563815,4480.0,1.244328097731),(
 'undecary',22816.0,-4480.0,0.803646563815,4480.0,1.244328097731),(
 'nonary',22816.0,-4480.0,0.803646563815,4480.0,1.244328097731),(
 'octonary',22816.0,-4480.0,0.803646563815,4480.0,1.244328097731),(
 'septenary',22816.0,-4480.0,0.803646563815,4480.0,1.244328097731),(
 'senary',27280.0,-8944.0,0.672140762463,8944.0,1.487783595113),(
 'quinary',27280.0,-8944.0,0.672140762463,8944.0,1.487783595113),(
 'quaternary',27280.0,-8944.0,0.672140762463,8944.0,1.487783595113),(
 'ternary',36224.0,-17888.0,0.506183745583,17888.0,1.975567190227),(
 'decimal',22816.0,-4480.0,0.803646563815,4480.0,1.244328097731),(
 'binary',45168.0,-26832.0,0.405951115834,26832.0,2.46335078534),('hex',
 18336.0,0.0,1.0,0.0,1.0),('octal',18336.0,0.0,1.0,0.0,1.0),('shell',
 40704.0,-22368.0,0.450471698113,22368.0,2.219895287958),('regex',31760.0
 ,-13424.0,0.577329974811,13424.0,1.732111692845),('js',31760.0,-13424.0,
 0.577329974811,13424.0,1.732111692845),('css',31760.0,-13424.0,
 0.577329974811,13424.0,1.732111692845),('hent',31760.0,-13424.0,
 0.577329974811,13424.0,1.732111692845),('uesc',27280.0,-8944.0,
 0.672140762463,8944.0,1.487783595113),('utf7',12400.0,5936.0,
 1.478709677419,-5936.0,0.676265270506),('puny',6656.0,11680.0,
 2.754807692308,-11680.0,0.363001745201),('pct',9136.0,9200.0,
 2.00700525394,-9200.0,0.498254799302),('qp',7040.0,11296.0,
 2.604545454545,-11296.0,0.383944153578),('base91',5960.0,12376.0,
 3.076510067114,-12376.0,0.325043630017),('z85',6064.0,12272.0,
 3.023746701847,-12272.0,0.330715532286),('base45',7160.0,11176.0,
 2.560893854749,-11176.0,0.390488656195),('base62',6464.0,11872.0,
 2.836633663366,-11872.0,0.352530541012),('base58',6560.0,11776.0,
 2.79512195122,-11776.0,0.357766143106),('base85',6048.0,12288.0,
 3.031746031746,-12288.0,0.329842931937),('base16',9392.0,8944.0,
 1.952299829642,-8944.0,0.512216404887),('base32',7648.0,10688.0,
 2.397489539749,-10688.0,0.417102966841),('base64',6432.0,11904.0,
 2.850746268657,-11904.0,0.350785340314),('yenc',5072.0,13264.0,
 3.615141955836,-13264.0,0.276614310646),('xxe',6256.0,12080.0,
 2.93094629156,-12080.0,0.341186736475),('uue',6256.0,12080.0,
 2.93094629156,-12080.0,0.341186736475),('hqx',6720.0,11616.0,
 2.728571428571,-11616.0,0.366492146597),('hog',4528.0,13808.0,
 4.049469964664,-13808.0,0.246945898778),('grp',4592.0,13744.0,
 3.993031358885,-13744.0,0.250436300175),('wad',4560.0,13776.0,
 4.021052631579,-13776.0,0.248691099476),('pak',4944.0,13392.0,
 3.708737864078,-13392.0,0.269633507853),('zoo',5056.0,13280.0,
 3.626582278481,-13280.0,0.275741710297),('arc',4584.0,13752.0,4.0,-
 13752.0,0.25),('lha',4648.0,13688.0,3.944922547332,-13688.0,
 0.253490401396),('arj',5248.0,13088.0,3.493902439024,-13088.0,
 0.286212914485),('cab',4976.0,13360.0,3.684887459807,-13360.0,
 0.271378708551),('rar',4744.0,13592.0,3.865092748735,-13592.0,
 0.25872600349),('ar',4880.0,13456.0,3.75737704918,-13456.0,
 0.266143106457),('cpio',8192.0,10144.0,2.23828125,-10144.0,
 0.446771378709),('tar',81920.0,-63584.0,0.223828125,63584.0,
 4.467713787086),('7z',5152.0,13184.0,3.55900621118,-13184.0,
 0.280977312391),('zip',4536.0,13800.0,4.042328042328,-13800.0,
 0.247382198953),('zlib',3624.0,14712.0,5.059602649007,-14712.0,
 0.197643979058),('gzip',3720.0,14616.0,4.929032258065,-14616.0,
 0.202879581152),('xz',4800.0,13536.0,3.82,-13536.0,0.261780104712),(
 'bzip2',4138.0,14198.0,4.431126147898,-14198.0,0.225676265271),('lzx',
 3660.0,14676.0,5.009836065574,-14676.0,0.199607329843),('lznt1',4176.0,
 14160.0,4.390804597701,-14160.0,0.227748691099),('lzrw',4160.0,14176.0,
 4.407692307692,-14176.0,0.22687609075),('lzjb',4176.0,14160.0,
 4.390804597701,-14160.0,0.227748691099),('lzf',4024.0,14312.0,
 4.556660039761,-14312.0,0.219458987784),('lzma',4779.0,13557.0,
 3.836785938481,-13557.0,0.260634816754),('lzo',4104.0,14232.0,
 4.46783625731,-14232.0,0.223821989529),('snappy',4016.0,14320.0,
 4.565737051793,-14320.0,0.219022687609),('lz4',4136.0,14200.0,
 4.433268858801,-14200.0,0.225567190227),('zstd',4051.0,14285.0,
 4.526289804986,-14285.0,0.220931500873),('brotli',5945.0,12391.0,
 3.084272497897,-12391.0,0.32422556719),('deflate',3810.0,14526.0,
 4.812598425197,-14526.0,0.207787958115),('lzss',3752.0,14584.0,
 4.886993603412,-14584.0,0.20462478185),('lzw',3804.0,14532.0,
 4.820189274448,-14532.0,0.207460732984),('lz77',3752.0,14584.0,
 4.886993603412,-14584.0,0.20462478185),('adaptive_huffman',4437.0,
 13899.0,4.132521974307,-13899.0,0.241982984293),('elias_delta',4500.0,
 13836.0,4.074666666667,-13836.0,0.245418848168),('elias_gamma',4734.0,
 13602.0,3.873257287706,-13602.0,0.258180628272),('elias_omega',5120.0,
 13216.0,3.58125,-13216.0,0.279232111693),('package_merge',3539.0,14797.0
 ,5.181124611472,-14797.0,0.193008289703),('golomb',3580.0,14756.0,
 5.121787709497,-14756.0,0.195244328098),('huffman',3539.0,14797.0,
 5.181124611472,-14797.0,0.193008289703),('shannon_length',3813.0,14523.0
 ,4.808811959087,-14523.0,0.207951570681),('fixed_length',4336.0,14000.0,
 4.228782287823,-14000.0,0.23647469459),('byte_8n',4336.0,14000.0,
 4.228782287823,-14000.0,0.23647469459),('arithmetic_ideal',
 3523.320978053132,14812.679021946868,5.204180974205,-14812.679021946868,
 0.192153194702),('arithmetic_terminated',3525.320978053132,
 14810.679021946868,5.201228516254,-14810.679021946868,0.192262269745),(
 'adaptive_arithmetic',3760.590268250474,14575.409731749525,4.87583030643
 ,-14575.409731749525,0.205093273792),('tans',3537.0,14799.0,
 5.184054283291,-14799.0,0.19289921466),('rans',3552.0,14784.0,
 5.162162162162,-14784.0,0.193717277487),('dmc',4238.065533913512,
 14097.934466086488,4.326502233926,-14097.934466086488,0.231133591509),(
 'repair',3768.0,14568.0,4.866242038217,-14568.0,0.205497382199),('ctw',
 3514.357041229868,14821.642958770131,5.217455080655,-14821.642958770131,
 0.191664323802),('ppm',3540.125631334112,14795.874368665889,
 5.179477202082,-14795.874368665889,0.193069678847),('bwt_mtf',
 3240.722493223945,15095.277506776056,5.657997572559,-15095.277506776056,
 0.176740973671),('lz78',4581.0,13755.0,4.00261951539,-13755.0,
 0.249836387435)),([(1,0,'literal',1,1,('TOL',9),8,8),(2,0,'literal',2,1,
 ('dataclass',37),8,16),(3,0,'literal',3,1,('Report',8),8,24),(4,0,
 'literal',4,1,('checks',35),8,32),(5,0,'literal',5,1,('list',72),8,40),(
 6,0,'literal',6,1,('dict',43),8,48),(7,0,'literal',7,1,('str',115),8,56)
 ,(8,0,'literal',8,1,('str',115),8,64),(9,0,'literal',9,1,('field',56),8,
 72),(10,0,'literal',10,1,('default_factory',39),8,80)],[(533,0,'literal'
 ,533,1,('failures',55),8,4264),(534,0,'literal',534,1,('report',95),8,
 4272),(535,0,'literal',535,1,('warnings',129),8,4280),(536,0,'literal',
 536,1,('report',95),8,4288),(537,0,'literal',537,1,('failed',54),8,4296)
 ,(538,0,'literal',538,1,('failed',54),8,4304),(539,0,'literal',539,1,(
 '__name__',13),8,4312),(540,0,'literal',540,1,('exit',53),8,4320),(541,0
 ,'literal',541,1,('sys',120),8,4328),(542,0,'literal',542,1,('main',74),
 8,4336)]),((1,1,496,496.0,496.0,0.0,0.0,0.0,0.0,0.0,0.0),(2,2,496,248.0,
 248.0,0.0,1.0,-248.0,0.5,-248.0,0.5),(4,4,496,124.0,124.0,0.0,1.0,-124.0
 ,0.5,-124.0,0.5),(8,8,560,70.0,70.0,64.0,1.129032258065,-54.0,
 0.564516129032,-54.0,0.564516129032),(16,16,720,45.0,45.0,160.0,
 1.285714285714,-25.0,0.642857142857,-25.0,0.642857142857),(32,32,1120,
 35.0,35.0,400.0,1.555555555556,-10.0,0.777777777778,-10.0,0.777777777778
 ),(64,64,2032,31.75,31.75,912.0,1.814285714286,-3.25,0.907142857143,-
 3.25,0.907142857143),(128,128,3616,28.25,28.25,1584.0,1.779527559055,-
 3.5,0.889763779528,-3.5,0.889763779528),(256,256,7840,30.625,30.625,
 4224.0,2.16814159292,2.375,1.08407079646,2.375,1.08407079646),(542,542,
 18336,33.830258302583,33.830258302583,10496.0,2.338775510204,
 3.205258302583,1.104661495595,3.205258302583,1.104661495595)))
EXPECTED_PRIMARY=33.830258302583
EXPECTED_VARIANTS=((('line_76',18256,33.682656826568,13920,4336,542,0,0,-
 0.147601476015,0.995636998255,True),('line_72',18288,33.741697416974,
 13952,4336,542,0,0,-0.088560885609,0.997382198953,True),('no_wrapping',
 17808,32.856088560886,13472,4336,542,0,0,-0.974169741697,0.971204188482,
 True),('escape_boundary_60',18384,33.918819188192,14048,4336,542,0,0,
 0.088560885609,1.002617801047,True),('minimal_heptaquadragesary',16936,
 31.247232472325,12600,4336,542,0,0,-2.583025830258,0.923647469459,True),
 ('hexaquadragesary_escape',18336,33.830258302583,14000,4336,542,0,0,0.0,
 1.0,True),('pentaquadragesary_escape',18336,33.830258302583,14000,4336,
 542,0,0,0.0,1.0,True),('tetraquadragesary_escape',18336,33.830258302583,
 14000,4336,542,0,0,0.0,1.0,True),('triquadragesary_escape',18336,
 33.830258302583,14000,4336,542,0,0,0.0,1.0,True),(
 'duoquadragesary_escape',18336,33.830258302583,14000,4336,542,0,0,0.0,
 1.0,True),('henaquadragesary_escape',18336,33.830258302583,14000,4336,
 542,0,0,0.0,1.0,True),('quadragesary_escape',18336,33.830258302583,14000
 ,4336,542,0,0,0.0,1.0,True),('enneatriacontary_escape',18336,
 33.830258302583,14000,4336,542,0,0,0.0,1.0,True),(
 'octatriacontary_escape',18336,33.830258302583,14000,4336,542,0,0,0.0,
 1.0,True),('heptatriacontary_escape',18336,33.830258302583,14000,4336,
 542,0,0,0.0,1.0,True),('hexatriacontary_escape',18336,33.830258302583,
 14000,4336,542,0,0,0.0,1.0,True),('pentatriacontary_escape',18336,
 33.830258302583,14000,4336,542,0,0,0.0,1.0,True),(
 'tetratriacontary_escape',18336,33.830258302583,14000,4336,542,0,0,0.0,
 1.0,True),('tritriacontary_escape',18336,33.830258302583,14000,4336,542,
 0,0,0.0,1.0,True),('dotriacontary_escape',18336,33.830258302583,14000,
 4336,542,0,0,0.0,1.0,True),('hentriacontary_escape',18336,
 33.830258302583,14000,4336,542,0,0,0.0,1.0,True),('triacontary_escape',
 18336,33.830258302583,14000,4336,542,0,0,0.0,1.0,True),(
 'enneaicosary_escape',18336,33.830258302583,14000,4336,542,0,0,0.0,1.0,
 True),('octaicosary_escape',18336,33.830258302583,14000,4336,542,0,0,0.0
 ,1.0,True),('heptaicosary_escape',18336,33.830258302583,14000,4336,542,0
 ,0,0.0,1.0,True),('hexaicosary_escape',18336,33.830258302583,14000,4336,
 542,0,0,0.0,1.0,True),('pentaicosary_escape',18336,33.830258302583,14000
 ,4336,542,0,0,0.0,1.0,True),('icositetradary_escape',18336,
 33.830258302583,14000,4336,542,0,0,0.0,1.0,True),('icositridary_escape',
 18336,33.830258302583,14000,4336,542,0,0,0.0,1.0,True),(
 'icosididary_escape',18336,33.830258302583,14000,4336,542,0,0,0.0,1.0,
 True),('icosihenary_escape',18336,33.830258302583,14000,4336,542,0,0,0.0
 ,1.0,True),('icosary_escape',18336,33.830258302583,14000,4336,542,0,0,
 0.0,1.0,True),('enneadecary_escape',18336,33.830258302583,14000,4336,542
 ,0,0,0.0,1.0,True),('octodecary_escape',18336,33.830258302583,14000,4336
 ,542,0,0,0.0,1.0,True),('heptadecary_escape',18336,33.830258302583,14000
 ,4336,542,0,0,0.0,1.0,True),('hexadecary_escape',18336,33.830258302583,
 14000,4336,542,0,0,0.0,1.0,True),('pentadecary_escape',22816,
 42.09594095941,18480,4336,542,0,0,8.265682656827,1.244328097731,True),(
 'tetradecary_escape',22816,42.09594095941,18480,4336,542,0,0,
 8.265682656827,1.244328097731,True),('tridecary_escape',22816,
 42.09594095941,18480,4336,542,0,0,8.265682656827,1.244328097731,True),(
 'duodecary_escape',22816,42.09594095941,18480,4336,542,0,0,
 8.265682656827,1.244328097731,True),('undecary_escape',22816,
 42.09594095941,18480,4336,542,0,0,8.265682656827,1.244328097731,True),(
 'nonary_escape',22816,42.09594095941,18480,4336,542,0,0,8.265682656827,
 1.244328097731,True),('octonary_escape',22816,42.09594095941,18480,4336,
 542,0,0,8.265682656827,1.244328097731,True),('septenary_escape',22816,
 42.09594095941,18480,4336,542,0,0,8.265682656827,1.244328097731,True),(
 'senary_escape',27280,50.332103321033,22944,4336,542,0,0,16.50184501845,
 1.487783595113,True),('quinary_escape',27280,50.332103321033,22944,4336,
 542,0,0,16.50184501845,1.487783595113,True),('quaternary_escape',27280,
 50.332103321033,22944,4336,542,0,0,16.50184501845,1.487783595113,True),(
 'ternary_escape',36224,66.833948339483,31888,4336,542,0,0,33.0036900369,
 1.975567190227,True),('decimal_escape',22816,42.09594095941,18480,4336,
 542,0,0,8.265682656827,1.244328097731,True),('decimal_entity',27280,
 50.332103321033,22944,4336,542,0,0,16.50184501845,1.487783595113,True),(
 'binary_escape',45168,83.335793357934,40832,4336,542,0,0,49.505535055351
 ,2.46335078534,True),('hex_escape',18336,33.830258302583,14000,4336,542,
 0,0,0.0,1.0,True),('octal_escape',18336,33.830258302583,14000,4336,542,0
 ,0,0.0,1.0,True),('shell_escape',40704,75.09963099631,36368,4336,542,0,0
 ,41.269372693727,2.219895287958,True),('regex_escape',31760,
 58.59778597786,27424,4336,542,0,0,24.767527675277,1.732111692845,True),(
 'js_escape',31760,58.59778597786,27424,4336,542,0,0,24.767527675277,
 1.732111692845,True),('css_escape',31760,58.59778597786,27424,4336,542,0
 ,0,24.767527675277,1.732111692845,True),('html_entity',31760,
 58.59778597786,27424,4336,542,0,0,24.767527675277,1.732111692845,True),(
 'chr_printable',8168,15.070110701107,3832,4336,542,0,0,-18.760147601476,
 0.445462478185,True),('checksum_double_sha256',18480,34.09594095941,
 14144,4336,542,0,0,0.265682656827,1.007853403141,True),('lf',18048,
 33.29889298893,13712,4336,542,0,0,-0.531365313653,0.984293193717,True),(
 'longer_label',18416,33.977859778598,14080,4336,542,0,0,0.147601476015,
 1.004363001745,True),('no_header_footer',17888,33.0036900369,13552,4336,
 542,0,0,-0.826568265683,0.975567190227,True),('header_footer_excluded',
 17888,33.0036900369,13552,4336,542,0,0,-0.826568265683,0.975567190227,
 True),('crlfs_excluded',17760,32.767527675277,13424,4336,542,0,0,-
 1.062730627306,0.968586387435,True),('container_excluded',4336,8.0,0,
 4336,542,0,0,-25.830258302583,0.23647469459,True),('data_8bit',18336,
 33.830258302583,14000,4336,542,0,0,0.0,1.0,True),('data_utf8_newline',
 120176,221.726937269373,91152,29024,542,0,0,187.89667896679,
 6.55410122164,True),('data_dictionary',49328,91.011070110701,44992,4336,
 542,0,0,57.180811808118,2.690226876091,True),('reversed',18336,
 33.830258302583,14000,4336,542,0,0,0.0,1.0,True),('hapax_merged',16128,
 29.756457564576,12334,3794,542,0,0,-4.073800738007,0.879581151832,True),
 ('hapax_removed',15232,29.808219178082,11655,3577,511,0,0,-
 4.022039124501,0.881111190801,True),('dis_merged',16128,29.756457564576,
 12334,3794,542,0,0,-4.073800738007,0.879581151832,True),(
 'cap_2_overflow',18336,33.830258302583,14000,4336,542,0,0,0.0,1.0,True),
 ('cap_3_overflow',18336,33.830258302583,14000,4336,542,0,0,0.0,1.0,True)
 ,('cap_5_overflow',18336,33.830258302583,14000,4336,542,0,0,0.0,1.0,True
 )),(('first_half',8304,30.642066420664,6407,1897,271,0,0,-3.188191881919
 ,0.905759162304,True),('second_half',8304,30.642066420664,6407,1897,271,
 0,0,-3.188191881919,0.905759162304,True),('even_positions',8304,
 30.642066420664,6407,1897,271,0,0,-3.188191881919,0.905759162304,True),(
 'odd_positions',8304,30.642066420664,6407,1897,271,0,0,-3.188191881919,
 0.905759162304,True)),(('drop_one_hapax_type',18304,33.833641404806,
 13976,4328,541,0,0,0.003383102223,1.000100002258,True),(
 'duplicate_hapax',19360,33.787085514834,14776,4584,573,0,0,-
 0.043172787749,0.998723841025,True)))
EXPECTED_ENTROPY_COMP=[('heptaquadragesary',33.830258302583,
 27.329666092153,5.204180974205,0.0,1.0,469.674171439293,0.0),(
 'hexaquadragesary',33.830258302583,27.329666092153,5.204180974205,0.0,
 1.0,469.674171439293,0.0),('pentaquadragesary',33.830258302583,
 27.329666092153,5.204180974205,0.0,1.0,469.674171439293,0.0),(
 'tetraquadragesary',33.830258302583,27.329666092153,5.204180974205,0.0,
 1.0,469.674171439293,0.0),('triquadragesary',33.830258302583,
 27.329666092153,5.204180974205,0.0,1.0,469.674171439293,0.0),(
 'duoquadragesary',33.830258302583,27.329666092153,5.204180974205,0.0,1.0
 ,469.674171439293,0.0),('henaquadragesary',33.830258302583,
 27.329666092153,5.204180974205,0.0,1.0,469.674171439293,0.0),(
 'quadragesary',33.830258302583,27.329666092153,5.204180974205,0.0,1.0,
 469.674171439293,0.0),('enneatriacontary',33.830258302583,
 27.329666092153,5.204180974205,0.0,1.0,469.674171439293,0.0),(
 'octatriacontary',33.830258302583,27.329666092153,5.204180974205,0.0,1.0
 ,469.674171439293,0.0),('heptatriacontary',33.830258302583,
 27.329666092153,5.204180974205,0.0,1.0,469.674171439293,0.0),(
 'hexatriacontary',33.830258302583,27.329666092153,5.204180974205,0.0,1.0
 ,469.674171439293,0.0),('pentatriacontary',33.830258302583,
 27.329666092153,5.204180974205,0.0,1.0,469.674171439293,0.0),(
 'tetratriacontary',33.830258302583,27.329666092153,5.204180974205,0.0,
 1.0,469.674171439293,0.0),('tritriacontary',33.830258302583,
 27.329666092153,5.204180974205,0.0,1.0,469.674171439293,0.0),(
 'dotriacontary',33.830258302583,27.329666092153,5.204180974205,0.0,1.0,
 469.674171439293,0.0),('hentriacontary',33.830258302583,27.329666092153,
 5.204180974205,0.0,1.0,469.674171439293,0.0),('triacontary',
 33.830258302583,27.329666092153,5.204180974205,0.0,1.0,469.674171439293,
 0.0),('enneaicosary',33.830258302583,27.329666092153,5.204180974205,0.0,
 1.0,469.674171439293,0.0),('octaicosary',33.830258302583,27.329666092153
 ,5.204180974205,0.0,1.0,469.674171439293,0.0),('heptaicosary',
 33.830258302583,27.329666092153,5.204180974205,0.0,1.0,469.674171439293,
 0.0),('hexaicosary',33.830258302583,27.329666092153,5.204180974205,0.0,
 1.0,469.674171439293,0.0),('pentaicosary',33.830258302583,
 27.329666092153,5.204180974205,0.0,1.0,469.674171439293,0.0),(
 'icositetradary',33.830258302583,27.329666092153,5.204180974205,0.0,1.0,
 469.674171439293,0.0),('icositridary',33.830258302583,27.329666092153,
 5.204180974205,0.0,1.0,469.674171439293,0.0),('icosididary',
 33.830258302583,27.329666092153,5.204180974205,0.0,1.0,469.674171439293,
 0.0),('icosihenary',33.830258302583,27.329666092153,5.204180974205,0.0,
 1.0,469.674171439293,0.0),('icosary',33.830258302583,27.329666092153,
 5.204180974205,0.0,1.0,469.674171439293,0.0),('enneadecary',
 33.830258302583,27.329666092153,5.204180974205,0.0,1.0,469.674171439293,
 0.0),('octodecary',33.830258302583,27.329666092153,5.204180974205,0.0,
 1.0,469.674171439293,0.0),('heptadecary',33.830258302583,27.329666092153
 ,5.204180974205,0.0,1.0,469.674171439293,0.0),('hexadecary',
 33.830258302583,27.329666092153,5.204180974205,0.0,1.0,469.674171439293,
 0.0),('pentadecary',42.09594095941,35.595348748979,6.475708611881,
 8.265682656827,1.244328097731,611.724119658011,142.049948218717),(
 'tetradecary',42.09594095941,35.595348748979,6.475708611881,
 8.265682656827,1.244328097731,611.724119658011,142.049948218717),(
 'tridecary',42.09594095941,35.595348748979,6.475708611881,8.265682656827
 ,1.244328097731,611.724119658011,142.049948218717),('duodecary',
 42.09594095941,35.595348748979,6.475708611881,8.265682656827,
 1.244328097731,611.724119658011,142.049948218717),('undecary',
 42.09594095941,35.595348748979,6.475708611881,8.265682656827,
 1.244328097731,611.724119658011,142.049948218717),('nonary',
 42.09594095941,35.595348748979,6.475708611881,8.265682656827,
 1.244328097731,611.724119658011,142.049948218717),('octonary',
 42.09594095941,35.595348748979,6.475708611881,8.265682656827,
 1.244328097731,611.724119658011,142.049948218717),('septenary',
 42.09594095941,35.595348748979,6.475708611881,8.265682656827,
 1.244328097731,611.724119658011,142.049948218717),('senary',
 50.332103321033,43.831511110603,7.742695079423,16.50184501845,
 1.487783595113,753.26674663309,283.592575193797),('quinary',
 50.332103321033,43.831511110603,7.742695079423,16.50184501845,
 1.487783595113,753.26674663309,283.592575193797),('quaternary',
 50.332103321033,43.831511110603,7.742695079423,16.50184501845,
 1.487783595113,753.26674663309,283.592575193797),('ternary',
 66.833948339483,60.333356129053,10.281209184642,33.0036900369,
 1.975567190227,1036.859321826887,567.185150387593),('decimal',
 42.09594095941,35.595348748979,6.475708611881,8.265682656827,
 1.244328097731,611.724119658011,142.049948218717),('binary',
 83.335793357934,76.835201147503,12.81972328986,49.505535055351,
 2.46335078534,1320.451897020683,850.77772558139),('hex',33.830258302583,
 27.329666092153,5.204180974205,0.0,1.0,469.674171439293,0.0),('octal',
 33.830258302583,27.329666092153,5.204180974205,0.0,1.0,469.674171439293,
 0.0),('shell',75.09963099631,68.59903878588,11.552736822318,
 41.269372693727,2.219895287958,1178.909270045604,709.235098606311),(
 'regex',58.59778597786,52.09719376743,9.0142227171,24.767527675277,
 1.732111692845,895.316694851807,425.642523412514),('js',58.59778597786,
 52.09719376743,9.0142227171,24.767527675277,1.732111692845,
 895.316694851807,425.642523412514),('css',58.59778597786,52.09719376743,
 9.0142227171,24.767527675277,1.732111692845,895.316694851807,
 425.642523412514),('hent',58.59778597786,52.09719376743,9.0142227171,
 24.767527675277,1.732111692845,895.316694851807,425.642523412514),(
 'uesc',50.332103321033,43.831511110603,7.742695079423,16.50184501845,
 1.487783595113,753.26674663309,283.592575193797),('utf7',22.878228782288
 ,16.377636571858,3.519406854283,-10.952029520295,0.676265270506,
 281.457990049493,-188.216181389801),('puny',12.280442804428,
 5.779850593998,1.889126775977,-21.549815498155,0.363001745201,
 99.329663583352,-370.344507855942),('pct',16.856088560886,
 10.355496350455,2.593008146833,-16.974169741697,0.498254799302,
 177.964456347284,-291.709715092009),('qp',12.988929889299,6.488337678869
 ,1.998114859206,-20.841328413284,0.383944153578,111.50537343067,-
 358.168798008623),('base91',10.9963099631,4.495717752669,1.691585875123,
 -22.833948339483,0.325043630017,77.261189485087,-392.412981954207),(
 'z85',11.188191881919,4.687599671489,1.721103480998,-22.642066420664,
 0.330715532286,80.558777568735,-389.115393870558),('base45',
 13.210332103321,6.709739892891,2.032173635215,-20.619926199262,
 0.390488656195,115.310282757957,-354.363888681336),('base62',
 11.926199261993,5.425607051562,1.834632734362,-21.90405904059,
 0.352530541012,93.241808659692,-376.432362779601),('base58',
 12.10332103321,5.60272882278,1.861879755169,-21.726937269373,
 0.357766143106,96.285736121522,-373.388435317772),('base85',
 11.158671586716,4.658079376286,1.716562310863,-22.671586715867,
 0.329842931937,80.051456325097,-389.622715114196),('base16',
 17.328413284133,10.827821073703,2.665666868986,-16.50184501845,
 0.512216404887,186.081596245497,-283.592575193797),('base32',
 14.110701107011,7.610108896581,2.170679324319,-19.719557195572,
 0.417102966841,130.783580688925,-338.890590750369),('base64',
 11.867158671587,5.366566461157,1.825550394093,-21.963099630996,
 0.350785340314,92.227166172416,-377.447005266878),('yenc',9.357933579336
 ,2.857341368906,1.439550932655,-24.472324723247,0.276614310646,
 49.104860463162,-420.569310976131),('xxe',11.542435424354,5.041843213924
 ,1.775597522613,-22.287822878229,0.341186736475,86.646632492395,-
 383.027538946899),('uue',11.542435424354,5.041843213924,1.775597522613,-
 22.287822878229,0.341186736475,86.646632492395,-383.027538946899),('hqx'
 ,12.39852398524,5.89793177481,1.907291456515,-21.431734317343,
 0.366492146597,101.358948557905,-368.315222881389),('hog',8.354243542435
 ,1.853651332005,1.28515114808,-25.476014760148,0.246945898778,
 31.855938179461,-437.818233259833),('grp',8.472324723247,1.971732512817,
 1.303315828618,-25.357933579336,0.250436300175,33.885223154014,-
 435.78894828528),('wad',8.413284132841,1.912691922411,1.294233488349,-
 25.416974169742,0.248691099476,32.870580666737,-436.803590772556),('pak'
 ,9.121771217712,2.621179007282,1.403221571579,-24.708487084871,
 0.269633507853,45.046290514056,-424.627880925237),('zoo',9.328413284133,
 2.827821073703,1.435009762521,-24.50184501845,0.275741710297,
 48.597539219524,-421.07663221977),('arc',8.457564575646,1.956972365216,
 1.301045243551,-25.372693726937,0.25,33.631562532195,-436.042608907099),
 ('lha',8.575645756458,2.075053546027,1.319209924089,-25.254612546125,
 0.253490401396,35.660847506748,-434.013323932546),('arj',9.682656826568,
 3.182064616138,1.489503804135,-24.147601476015,0.286212914485,
 54.685394143183,-414.98877729611),('cab',9.180811808118,2.680219597688,
 1.412303911848,-24.649446494465,0.271378708551,46.060933001333,-
 423.613238437961),('rar',8.752767527675,2.252175317245,1.346456944897,-
 25.077490774908,0.25872600349,38.704774968578,-430.969396470716),('ar',
 9.0036900369,2.50309782647,1.38505689104,-24.826568265683,0.266143106457
 ,43.017005539503,-426.657165899791),('cpio',15.114391143911,
 8.613798933481,2.325079108894,-18.715867158672,0.446771378709,
 148.032502972626,-321.641668466667),('tar',151.143911439114,
 144.643319228684,23.250791088942,117.313653136531,4.467713787086,
 2485.768793657805,2016.094622218511),('7z',9.505535055351,3.00494284492,
 1.462256783328,-24.324723247232,0.280977312391,51.641466681354,-
 418.03270475794),('zip',8.369003690037,1.868411479607,1.287421733147,-
 25.461254612546,0.247382198953,32.10959880128,-437.564572638014),('zlib'
 ,6.686346863469,0.185754653039,1.028575035478,-27.143911439114,
 0.197643979058,3.192287913898,-466.481883525395),('gzip',6.863468634686,
 0.362876424256,1.055822056285,-26.966789667897,0.202879581152,
 6.236215375728,-463.437956063566),('xz',8.856088560886,2.355496350455,
 1.362351040368,-24.974169741697,0.261780104712,40.480399321311,-
 429.193772117982),('bzip2',7.634686346863,1.134094136433,1.17446012605,-
 26.19557195572,0.225676265271,19.489982865778,-450.184188573516),('lzx',
 6.752767527675,0.252175317245,1.03879266828,-27.077490774908,
 0.199607329843,4.333760712084,-465.340410727209),('lznt1',7.70479704797,
 1.20420483754,1.18524540512,-26.125461254613,0.227748691099,
 20.694870819419,-448.979300619875),('lzrw',7.675276752768,1.174684542337
 ,1.180704234985,-26.154981549815,0.22687609075,20.18754957578,-
 449.486621863513),('lzjb',7.70479704797,1.20420483754,1.18524540512,-
 26.125461254613,0.227748691099,20.694870819419,-448.979300619875),('lzf'
 ,7.424354243542,0.923762033112,1.142104288842,-26.405904059041,
 0.219458987784,15.875319004855,-453.798852434438),('lzma',8.817343173432
 ,2.316750963002,1.356390754566,-25.012915129151,0.260634816754,
 39.814540189036,-429.859631250257),('lzo',7.571955719557,1.071363509127,
 1.164810139514,-26.258302583026,0.223821989529,18.411925223046,-
 451.262246216247),('snappy',7.409594095941,0.909001885511,1.139833703774
 ,-26.420664206642,0.219022687609,15.621658383036,-454.052513056258),(
 'lz4',7.630996309963,1.130404099533,1.173892479783,-26.19926199262,
 0.225567190227,19.426567710323,-450.24760372897),('zstd',7.474169741697,
 0.973577531267,1.149767513444,-26.356088560886,0.220931500873,
 16.731423603495,-452.942747835799),('brotli',10.968634686347,
 4.468042475917,1.687328528122,-22.861623616236,0.32422556719,
 76.785575819176,-392.888595620118),('deflate',7.029520295203,
 0.528928084773,1.081366138292,-26.80073800738,0.207787958115,
 9.089897371193,-460.5842740681),('lzss',6.922509225092,0.421917014662,
 1.064904396554,-26.907749077491,0.20462478185,7.250857863004,-
 462.423313576289),('lzw',7.018450184502,0.517857974072,1.079663199491,-
 26.811808118081,0.207460732984,8.899651904829,-460.774519534465),('lz77'
 ,6.922509225092,0.421917014662,1.064904396554,-26.907749077491,
 0.20462478185,7.250857863004,-462.423313576289),('adaptive_huffman',
 8.186346863469,1.685754653039,1.25932324294,-25.643911439114,
 0.241982984293,28.970548606268,-440.703622833025),('elias_delta',
 8.30258302583,1.8019908154,1.277204100345,-25.527675276753,
 0.245418848168,30.968126003094,-438.7060454362),('elias_gamma',
 8.734317343173,2.233725132743,1.343618713563,-25.09594095941,
 0.258180628272,38.387699191304,-431.28647224799),('elias_omega',
 9.446494464945,2.945902254515,1.453174443059,-24.383763837638,
 0.279232111693,50.626824194077,-419.047347245216),('package_merge',
 6.529520295203,0.028928084773,1.004450069138,-27.30073800738,
 0.193008289703,0.49714380707,-469.177027632224),('package_merge_l',10.0,
 3.49940778957,1.538321383082,-23.830258302583,0.295593368237,
 60.139097512295,-409.535073926999),('golomb',6.605166051661,
 0.10457384123,1.016086817608,-27.225092250923,0.195244328098,
 1.797154493893,-467.877016945401),('golomb_m',25.0,18.49940778957,
 3.845803457705,-8.830258302583,0.738983420593,317.921704435994,-
 151.752467003299),('tans',6.525830258303,0.025238047872,1.003882422871,-
 27.30442804428,0.19289921466,0.433728651615,-469.240442787678),('tans_e'
 ,3525.0,3518.49940778957,542.258287536353,3491.169741697417,
 104.196662303665,60467.19665329916,59997.522481859865),('rans',
 6.553505535055,0.052913324625,1.008139769872,-27.276752767528,
 0.193717277487,0.909342317526,-468.764829121768),('rans_e',440.0,
 433.49940778957,67.686140855602,406.169741697417,13.006108202443,
 7449.907162658341,6980.232991219047),('dmc',7.819309103161,
 1.318716892731,1.202861039432,-26.010949199422,0.231133591509,
 22.662818560173,-447.01135287912),('dmc_states',25.0,18.49940778957,
 3.845803457705,-8.830258302583,0.738983420593,317.921704435994,-
 151.752467003299),('repair',6.952029520295,0.451437309865,1.069445566689
 ,-26.878228782288,0.205497382199,7.758179106643,-461.915992332651),(
 'repair_g_over_n',0.869003690037,-5.631588520393,0.133680695836,-
 32.961254612546,0.025687172775,-96.78170466057,-566.455876099863),('ctw'
 ,6.484053581605,-0.016538628825,0.997455827363,-27.346204720978,
 0.191664323802,-0.284224723567,-469.958396162861),('ppm',6.531597105782,
 0.031004895352,1.00476954935,-27.298661196801,0.193069678847,
 0.532834850089,-469.141336589205),('ppm_escapes_per_token',1.80442804428
 ,-4.69616416615,0.277579024475,-32.025830258303,0.053337696335,-
 80.705962752782,-550.380134192075),('bwt_mtf',5.979192791926,-
 0.521399418504,0.919792012539,-27.851065510657,0.176740973671,-
 8.960513423365,-478.634684862658),('bwt_run_count_share',0.797421731123,
 -5.703170479307,0.122669090032,-33.03283657146,0.023571257541,-
 98.011876925732,-567.686048365025),('lz78',8.452029520295,1.951437309865
 ,1.300193774151,-25.378228782288,0.249836387435,33.536439799013,-
 436.137731640281),('lz78_normalized_complexity',5.027019764587,-
 1.473572445843,0.773317199704,-28.803238537996,0.148595370441,-
 25.324089772025,-494.998261211318),('huffman',6.529520295203,
 0.028928084773,1.004450069138,-27.30073800738,0.193008289703,
 0.49714380707,-469.177027632224),('shannon_length',7.035055350554,
 0.534463140123,1.082217607692,-26.79520295203,0.207951570681,
 9.185020104375,-460.489151334918),('fixed_length',8.0,1.49940778957,
 1.230657106465,-25.830258302583,0.23647469459,25.768083255801,-
 443.906088183492),('arithmetic_ideal',6.50059221043,0.0,1.0,-
 27.329666092153,0.192153194702,0.0,-469.674171439293),(
 'arithmetic_terminated',6.504282247331,0.0036900369,1.000567646267,-
 27.325976055253,0.192262269745,0.063415155455,-469.610756283839),(
 'adaptive_arithmetic_alpha_0p5',6.938358428506,0.437766218076,
 1.067342513406,-26.891899874077,0.205093273792,7.523234461255,-
 462.150936978038),('simple_good_turing',6.192807988679,-0.307784221751,
 0.952652895031,-27.637450313904,0.183055297222,-5.289427936862,-
 474.963599376155),('simple_good_turing_full',6.712266697687,
 0.211674487256,1.032562339,-27.117991604896,0.198410152168,
 3.637733409614,-466.03643802968),('stupid_backoff',6.361782774289,-
 0.138809436141,0.978646647621,-27.468475528294,0.188050079825,-
 2.385510554271,-472.059681993564),('katz_backoff',6.668126366367,
 0.167534155937,1.025772137447,-27.162131936216,0.197105393247,
 2.879159431084,-466.795012008209),('jelinek_mercer',6.600668950182,
 0.100076739752,1.015395018871,-27.229589352401,0.19511139676,
 1.719869524384,-467.954301914909),('kneser_ney',6.50059221043,0.0,1.0,-
 27.329666092153,0.192153194702,0.0,-469.674171439293),(
 'modified_kneser_ney',6.647489784364,0.146897573934,1.022597567911,-
 27.182768518219,0.196495389568,2.524509303961,-467.149662135332),(
 'witten_bell',6.224803312087,-0.275788898344,0.957574804046,-
 27.605454990497,0.184001057763,-4.739572078375,-474.413743517669),(
 'witten_bell_full',6.72049987612,0.21990766569,1.033828866444,-
 27.109758426463,0.198653519462,3.779224756278,-465.894946683016),(
 'perks',6.341449803404,-0.159142407026,0.975518783232,-27.488808499179,
 0.18744905069,-2.734942970353,-472.409114409646),('laplace',
 6.552361689008,0.051769478578,1.007963809589,-27.277896613575,
 0.193683466156,0.889684743125,-468.784486696168),('jeffreys',
 6.462208498802,-0.038383711628,0.994095351564,-27.368049803781,
 0.191018597641,-0.659643549787,-470.33381498908),('wolpert_wolf',
 6.351530686462,-0.149061523968,0.977069547029,-27.478727616121,
 0.187747034907,-2.561697882701,-472.235869321994),('nsb',6.663647705073,
 0.163055494643,1.025083175404,-27.16661059751,0.196973006989,
 2.802191365484,-466.87198007381),('miller_madow',6.674940042862,
 0.174347832432,1.026820299872,-27.155318259721,0.197306801005,
 2.996255917057,-466.677915522236),('panzeri_treves',6.688559773433,
 0.187967563003,1.028915452149,-27.14169852915,0.197709391209,
 3.230317893872,-466.443853545422),('grassberger',6.467956936792,-
 0.032635273638,0.994979646072,-27.362301365791,0.191188517656,-
 0.560853727734,-470.235025167028),('hausser_strimmer',6.707881404605,
 0.207289194175,1.031887739988,-27.122376897978,0.198280525812,
 3.562369924105,-466.111801515189),('chao_shen',6.751391745788,
 0.250799535357,1.038581028811,-27.078866556795,0.199566662643,
 4.310117202646,-465.364054236647),('basharin_sd',0.058188565082,-
 6.442403645348,0.008951271392,-33.772069737501,0.001720015395,-
 110.715973770172,-580.390145209465),('jackknife_entropy',6.733235890433,
 0.232643680003,1.035788074759,-27.09702241215,0.199029987599,
 3.998099621029,-465.676071818265),('simpson',0.015754142781,-
 6.484838067649,0.002423493471,-33.814504159802,0.000465682013,-
 111.445230837104,-581.119402276398),('gini_simpson',0.984245857219,-
 5.516346353211,0.151408644837,-32.846012445364,0.029093654811,-
 94.801209574992,-564.475381014286),('renyi_2',5.9881249336,-
 0.51246727683,0.921166062992,-27.842133368983,0.177005001855,-
 8.807010038953,-478.481181478246),('berger_parker',0.049815498155,-
 6.450776712275,0.007663224602,-33.780442804428,0.001472513089,-
 110.859869171532,-580.534040610825)]
EXPECTED_RICHNESS_COMP=[('chao1',147.015625,56.46879615939,1.623641897595
 ,-15272935088.200178,9.626e-09),('chao1_bc',146.090909090909,
 55.544080250299,1.613429326698,-15272935089.124893,9.565e-09),(
 'zelterman',151.181910819505,60.635081978895,1.669654396021,-
 15272935084.033892,9.899e-09),('chao_bunge10',155.809547908232,
 65.262719067622,1.720762062054,-15272935079.406256,1.0202e-08),(
 'chao_lee',171.276839348301,80.730010507691,1.891582969182,-
 15272935063.938963,1.1214e-08),('efron_thisted10',157.0,66.45317115939,
 1.733909425767,-15272935078.215803,1.028e-08),('good_toulmin10',157.0,
 66.45317115939,1.733909425767,-15272935078.215803,1.028e-08),(
 'jackknife1',162.942804428044,72.395975587434,1.799541811838,-
 15272935072.272999,1.0669e-08),('jackknife2',162.005425923021,
 71.458597082411,1.789189395116,-15272935073.210377,1.0607e-08),(
 'bootstrap',148.900186709126,58.353357868516,1.644455014225,-
 15272935086.315617,9.749e-09),('good_turing_v_over_c',140.00782778865,
 49.46099894804,1.546247721553,-15272935095.207975,9.167e-09),('margalef'
 ,20.809287482061,-69.737541358549,0.229817959928,-15272935214.406515,
 1.362e-09),('menhinick',5.669885490556,-84.876943350054,0.062618266848,-
 15272935229.545918,3.71e-10),('ttr',0.243542435424,-90.303286405186,
 0.002689684869,-15272935234.972261,1.6e-11)]
EXPECTED_SHARES=((0.234848484848,0.242424242424,0.765151515152,
 0.057195571956,0.118081180812))
EXPECTED_SPECTRUM=[(1,31,0.234848484848,0.057195571956,0.234848484848,
 0.057195571956,0.079909443969,0.079909443969,0.057195571956,
 0.057195571956,33.830258302583,287.354838709677),(2,32,0.242424242424,
 0.118081180812,0.477272727273,0.175276752768,0.146809655399,
 0.226719099368,0.118081180812,0.175276752768,33.830258302583,189.4375),(
 3,19,0.143939393939,0.105166051661,0.621212121212,0.280442804428,
 0.121288873616,0.348007972984,0.105166051661,0.280442804428,
 33.830258302583,213.736842105263),(4,8,0.060606060606,0.059040590406,
 0.681818181818,0.339483394834,0.06432248743,0.412330460414,
 0.059040590406,0.339483394834,33.830258302583,246.75),(5,13,
 0.098484848485,0.119926199262,0.780303030303,0.459409594096,
 0.124715960952,0.537046421366,0.119926199262,0.459409594096,
 33.830258302583,302.923076923077),(6,7,0.05303030303,0.077490774908,
 0.833333333333,0.536900369004,0.077450177377,0.614496598743,
 0.077490774908,0.536900369004,33.830258302583,89.714285714286),(7,6,
 0.045454545455,0.077490774908,0.878787878788,0.614391143911,
 0.074799132595,0.689295731338,0.077490774908,0.614391143911,
 33.830258302583,237.5),(8,3,0.022727272727,0.044280442804,0.901515151515
 ,0.658671586716,0.041430110371,0.730725841709,0.044280442804,
 0.658671586716,33.830258302583,184.666666666667),(9,6,0.045454545455,
 0.09963099631,0.94696969697,0.758302583026,0.090613401431,0.82133924314,
 0.09963099631,0.758302583026,33.830258302583,203.333333333333),(10,0,0.0
 ,0.0,0.94696969697,0.758302583026,0.0,0.82133924314,0.0,0.758302583026,
 0.0,0.0),('gt10',7,0.05303030303,0.241697416974,1.0,1.0,0.17866075686,
 1.0,0.241697416974,1.0,33.830258302583,76.857142857143)]
EXPECTED_ELIGIBLE=(69,(0.019625891803,0.017041511197,0.010186966434,
 0.064887328485),(0.003383102223,0.003383102223,0.003383102223,
 0.003383102223),[(0,[]),(0,[]),(0,[]),(0,[]),(69,['ParseError','Path',
 'Report','TOL','add','add_argument','all','args','belt_default','book',
 'book_seeds','bounds','c','caps','check','checks','close','default',
 'defaults','dict','doc','doc_seeds','efforts','elem','exc','failed',
 'failures','float','floats','get','group','help','high','int','json',
 'list','low','match','object','overrides','parser','path','plugin',
 'print','re','read_text','readme','report','root','run_sh','runbook',
 'sdf','sdf_seeds','search_one','seed_default','seeds_match','self',
 'sorted','str','suction','tag','text','torque','track_bounds','type',
 'value','values','warnings','world']),(0,[])],[('report',27,
 4.32726153919,913.416974169742,0.064887328485,0.003383102223),('float',
 22,4.622717422717,744.265682656827,0.04666477434,0.003383102223),('str',
 21,4.689831618575,710.435424354244,0.043062234845,0.003383102223),(
 'text',19,4.83422152791,642.774907749077,0.03589848518,0.003383102223),(
 'add',17,4.994686200104,575.114391143911,0.028789316465,0.003383102223),
 ('int',14,5.274794119296,473.623616236162,0.018226545902,0.003383102223)
 ,('group',11,5.622717422717,372.132841328413,0.037914955421,
 0.003383102223),('ParseError',9,5.912224039912,304.472324723247,
 0.030904924434,0.003383102223),('Path',9,5.912224039912,304.472324723247
 ,0.030904924434,0.003383102223),('args',9,5.912224039912,
 304.472324723247,0.030904924434,0.003383102223)],[('Report',3,
 7.497186540633,101.490774907749,0.010186966434,0.003383102223),('all',3,
 7.497186540633,101.490774907749,0.010186966434,0.003383102223),(
 'book_seeds',3,7.497186540633,101.490774907749,0.010186966434,
 0.003383102223),('defaults',3,7.497186540633,101.490774907749,
 0.010186966434,0.003383102223),('help',3,7.497186540633,101.490774907749
 ,0.010186966434,0.003383102223),('high',3,7.497186540633,
 101.490774907749,0.010186966434,0.003383102223),('low',3,7.497186540633,
 101.490774907749,0.010186966434,0.003383102223),('match',3,
 7.497186540633,101.490774907749,0.010186966434,0.003383102223),('object'
 ,3,7.497186540633,101.490774907749,0.010186966434,0.003383102223),(
 'path',3,7.497186540633,101.490774907749,0.010186966434,0.003383102223)]
 ,[('ParseError',9,0.016605166052,5.912224039912,0.068048658334,
 0.015102233572,9,0,304.472324723247,0.016605166052,6.501528263776,
 33.833641404806,0.000936053346,1.000143995088,0.003383102223,
 1.000100002258,6.486369814039,33.861163227017,-0.014222396391,
 0.997812138351,0.030904924434,1.000913529071),('Path',9,0.016605166052,
 5.912224039912,0.068048658334,0.015102233572,9,0,304.472324723247,
 0.016605166052,6.501528263776,33.833641404806,0.000936053346,
 1.000143995088,0.003383102223,1.000100002258,6.486369814039,
 33.861163227017,-0.014222396391,0.997812138351,0.030904924434,
 1.000913529071),('Report',3,0.005535055351,7.497186540633,0.028763765938
 ,0.006383624927,3,0,101.490774907749,0.005535055351,6.498248342314,
 33.833641404806,-0.002343868116,0.999639437756,0.003383102223,
 1.000100002258,6.487037724611,33.840445269017,-0.01355448582,
 0.997914884463,0.010186966434,1.000301119972),('TOL',4,0.007380073801,
 7.082149041354,0.036228572991,0.008040310929,4,0,135.321033210332,
 0.007380073801,6.499154488332,33.833641404806,-0.001437722098,
 0.999778832135,0.003383102223,1.000100002258,6.485581689024,
 33.843866171004,-0.015010521406,0.997690899395,0.013607868421,
 1.000402239566),('add',17,0.031365313653,4.994686200104,0.108588367483,
 0.024099327291,17,0,575.114391143911,0.031365313653,6.503298214401,
 33.833641404806,0.002706003971,1.000416270377,0.003383102223,
 1.000100002258,6.50337945244,33.859047619048,0.00278724201,
 1.000428767398,0.028789316465,1.000850993102),('add_argument',7,
 0.012915129151,6.274794119296,0.056172492558,0.012466522099,7,0,
 236.811808118081,0.012915129151,6.500811783992,33.833641404806,
 0.000219573562,1.000033777471,0.003383102223,1.000100002258,
 6.484792617912,33.854205607477,-0.015799592518,0.997569514899,
 0.023947304894,1.000707866451),('all',3,0.005535055351,7.497186540633,
 0.028763765938,0.006383624927,3,0,101.490774907749,0.005535055351,
 6.498248342314,33.833641404806,-0.002343868116,0.999639437756,
 0.003383102223,1.000100002258,6.487037724611,33.840445269017,-
 0.01355448582,0.997914884463,0.010186966434,1.000301119972),('args',9,
 0.016605166052,5.912224039912,0.068048658334,0.015102233572,9,0,
 304.472324723247,0.016605166052,6.501528263776,33.833641404806,
 0.000936053346,1.000143995088,0.003383102223,1.000100002258,
 6.486369814039,33.861163227017,-0.014222396391,0.997812138351,
 0.030904924434,1.000913529071),('belt_default',8,0.014760147601,
 6.082149041354,0.062226191288,0.01381003679,8,0,270.642066420664,
 0.014760147601,6.501194050342,33.833641404806,0.000601839912,
 1.000092582321,0.003383102223,1.000100002258,6.485407912286,
 33.857677902622,-0.015184298145,0.997664166948,0.027419600039,
 1.000810505193),('book',7,0.012915129151,6.274794119296,0.056172492558,
 0.012466522099,7,0,236.811808118081,0.012915129151,6.500811783992,
 33.833641404806,0.000219573562,1.000033777471,0.003383102223,
 1.000100002258,6.484792617912,33.854205607477,-0.015799592518,
 0.997569514899,0.023947304894,1.000707866451),('book_seeds',3,
 0.005535055351,7.497186540633,0.028763765938,0.006383624927,3,0,
 101.490774907749,0.005535055351,6.498248342314,33.833641404806,-
 0.002343868116,0.999639437756,0.003383102223,1.000100002258,
 6.487037724611,33.840445269017,-0.01355448582,0.997914884463,
 0.010186966434,1.000301119972),('bounds',6,0.011070110701,6.497186540633
 ,0.049854315855,0.011064311054,6,0,202.981549815498,0.011070110701,
 6.500365249944,33.833641404806,-0.000226960486,0.999965086183,
 0.003383102223,1.000100002258,6.484570482703,33.850746268657,-
 0.016021727727,0.997535343364,0.020487966074,1.00060561069),('c',6,
 0.011070110701,6.497186540633,0.049854315855,0.011064311054,6,0,
 202.981549815498,0.011070110701,6.500365249944,33.833641404806,-
 0.000226960486,0.999965086183,0.003383102223,1.000100002258,
 6.484570482703,33.850746268657,-0.016021727727,0.997535343364,
 0.020487966074,1.00060561069),('caps',5,0.009225092251,6.760220946467,
 0.043227196393,0.009593535458,5,0,169.151291512915,0.009225092251,
 6.499828292355,33.833641404806,-0.000763918075,0.999882484849,
 0.003383102223,1.000100002258,6.484804047285,33.84729981378,-
 0.015788163145,0.997571273103,0.017041511197,1.000503735769),('check',4,
 0.007380073801,7.082149041354,0.036228572991,0.008040310929,4,0,
 135.321033210332,0.007380073801,6.499154488332,33.833641404806,-
 0.001437722098,0.999778832135,0.003383102223,1.000100002258,
 6.485581689024,33.843866171004,-0.015010521406,0.997690899395,
 0.013607868421,1.000402239566),('checks',6,0.011070110701,6.497186540633
 ,0.049854315855,0.011064311054,6,0,202.981549815498,0.011070110701,
 6.500365249944,33.833641404806,-0.000226960486,0.999965086183,
 0.003383102223,1.000100002258,6.484570482703,33.850746268657,-
 0.016021727727,0.997535343364,0.020487966074,1.00060561069),('close',5,
 0.009225092251,6.760220946467,0.043227196393,0.009593535458,5,0,
 169.151291512915,0.009225092251,6.499828292355,33.833641404806,-
 0.000763918075,0.999882484849,0.003383102223,1.000100002258,
 6.484804047285,33.84729981378,-0.015788163145,0.997571273103,
 0.017041511197,1.000503735769),('default',5,0.009225092251,
 6.760220946467,0.043227196393,0.009593535458,5,0,169.151291512915,
 0.009225092251,6.499828292355,33.833641404806,-0.000763918075,
 0.999882484849,0.003383102223,1.000100002258,6.484804047285,
 33.84729981378,-0.015788163145,0.997571273103,0.017041511197,
 1.000503735769),('defaults',3,0.005535055351,7.497186540633,
 0.028763765938,0.006383624927,3,0,101.490774907749,0.005535055351,
 6.498248342314,33.833641404806,-0.002343868116,0.999639437756,
 0.003383102223,1.000100002258,6.487037724611,33.840445269017,-
 0.01355448582,0.997914884463,0.010186966434,1.000301119972),('dict',5,
 0.009225092251,6.760220946467,0.043227196393,0.009593535458,5,0,
 169.151291512915,0.009225092251,6.499828292355,33.833641404806,-
 0.000763918075,0.999882484849,0.003383102223,1.000100002258,
 6.484804047285,33.84729981378,-0.015788163145,0.997571273103,
 0.017041511197,1.000503735769),('doc',7,0.012915129151,6.274794119296,
 0.056172492558,0.012466522099,7,0,236.811808118081,0.012915129151,
 6.500811783992,33.833641404806,0.000219573562,1.000033777471,
 0.003383102223,1.000100002258,6.484792617912,33.854205607477,-
 0.015799592518,0.997569514899,0.023947304894,1.000707866451),(
 'doc_seeds',5,0.009225092251,6.760220946467,0.043227196393,
 0.009593535458,5,0,169.151291512915,0.009225092251,6.499828292355,
 33.833641404806,-0.000763918075,0.999882484849,0.003383102223,
 1.000100002258,6.484804047285,33.84729981378,-0.015788163145,
 0.997571273103,0.017041511197,1.000503735769),('efforts',5,
 0.009225092251,6.760220946467,0.043227196393,0.009593535458,5,0,
 169.151291512915,0.009225092251,6.499828292355,33.833641404806,-
 0.000763918075,0.999882484849,0.003383102223,1.000100002258,
 6.484804047285,33.84729981378,-0.015788163145,0.997571273103,
 0.017041511197,1.000503735769),('elem',5,0.009225092251,6.760220946467,
 0.043227196393,0.009593535458,5,0,169.151291512915,0.009225092251,
 6.499828292355,33.833641404806,-0.000763918075,0.999882484849,
 0.003383102223,1.000100002258,6.484804047285,33.84729981378,-
 0.015788163145,0.997571273103,0.017041511197,1.000503735769),('exc',7,
 0.012915129151,6.274794119296,0.056172492558,0.012466522099,7,0,
 236.811808118081,0.012915129151,6.500811783992,33.833641404806,
 0.000219573562,1.000033777471,0.003383102223,1.000100002258,
 6.484792617912,33.854205607477,-0.015799592518,0.997569514899,
 0.023947304894,1.000707866451),('failed',4,0.007380073801,7.082149041354
 ,0.036228572991,0.008040310929,4,0,135.321033210332,0.007380073801,
 6.499154488332,33.833641404806,-0.001437722098,0.999778832135,
 0.003383102223,1.000100002258,6.485581689024,33.843866171004,-
 0.015010521406,0.997690899395,0.013607868421,1.000402239566),('failures'
 ,4,0.007380073801,7.082149041354,0.036228572991,0.008040310929,4,0,
 135.321033210332,0.007380073801,6.499154488332,33.833641404806,-
 0.001437722098,0.999778832135,0.003383102223,1.000100002258,
 6.485581689024,33.843866171004,-0.015010521406,0.997690899395,
 0.013607868421,1.000402239566),('float',22,0.040590405904,4.622717422717
 ,0.130060734424,0.028864751163,22,0,744.265682656827,0.040590405904,
 6.504004242923,33.833641404806,0.003412032493,1.000524880254,
 0.003383102223,1.000100002258,6.520259530816,33.876923076923,
 0.019667320386,1.00302546595,0.04666477434,1.001379379783),('floats',4,
 0.007380073801,7.082149041354,0.036228572991,0.008040310929,4,0,
 135.321033210332,0.007380073801,6.499154488332,33.833641404806,-
 0.001437722098,0.999778832135,0.003383102223,1.000100002258,
 6.485581689024,33.843866171004,-0.015010521406,0.997690899395,
 0.013607868421,1.000402239566),('get',5,0.009225092251,6.760220946467,
 0.043227196393,0.009593535458,5,0,169.151291512915,0.009225092251,
 6.499828292355,33.833641404806,-0.000763918075,0.999882484849,
 0.003383102223,1.000100002258,6.484804047285,33.84729981378,-
 0.015788163145,0.997571273103,0.017041511197,1.000503735769),('group',11
 ,0.020295202952,5.622717422717,0.079097929917,0.017554430049,11,0,
 372.132841328413,0.020295202952,6.502092296757,33.833641404806,
 0.001500086327,1.000230761487,0.003383102223,1.000100002258,
 6.489196949946,33.868173258004,-0.011395260484,0.998247042713,
 0.037914955421,1.001120740938),('help',3,0.005535055351,7.497186540633,
 0.028763765938,0.006383624927,3,0,101.490774907749,0.005535055351,
 6.498248342314,33.833641404806,-0.002343868116,0.999639437756,
 0.003383102223,1.000100002258,6.487037724611,33.840445269017,-
 0.01355448582,0.997914884463,0.010186966434,1.000301119972),('high',3,
 0.005535055351,7.497186540633,0.028763765938,0.006383624927,3,0,
 101.490774907749,0.005535055351,6.498248342314,33.833641404806,-
 0.002343868116,0.999639437756,0.003383102223,1.000100002258,
 6.487037724611,33.840445269017,-0.01355448582,0.997914884463,
 0.010186966434,1.000301119972),('int',14,0.025830258303,5.274794119296,
 0.094440814401,0.02095952033,14,0,473.623616236162,0.025830258303,
 6.502762880338,33.833641404806,0.002170669907,1.000333918793,
 0.003383102223,1.000100002258,6.495339510548,33.848484848485,-
 0.005252699882,0.999191965945,0.018226545902,1.000538764609),('json',4,
 0.007380073801,7.082149041354,0.036228572991,0.008040310929,4,0,
 135.321033210332,0.007380073801,6.499154488332,33.833641404806,-
 0.001437722098,0.999778832135,0.003383102223,1.000100002258,
 6.485581689024,33.843866171004,-0.015010521406,0.997690899395,
 0.013607868421,1.000402239566),('list',8,0.014760147601,6.082149041354,
 0.062226191288,0.01381003679,8,0,270.642066420664,0.014760147601,
 6.501194050342,33.833641404806,0.000601839912,1.000092582321,
 0.003383102223,1.000100002258,6.485407912286,33.857677902622,-
 0.015184298145,0.997664166948,0.027419600039,1.000810505193),('low',3,
 0.005535055351,7.497186540633,0.028763765938,0.006383624927,3,0,
 101.490774907749,0.005535055351,6.498248342314,33.833641404806,-
 0.002343868116,0.999639437756,0.003383102223,1.000100002258,
 6.487037724611,33.840445269017,-0.01355448582,0.997914884463,
 0.010186966434,1.000301119972),('match',3,0.005535055351,7.497186540633,
 0.028763765938,0.006383624927,3,0,101.490774907749,0.005535055351,
 6.498248342314,33.833641404806,-0.002343868116,0.999639437756,
 0.003383102223,1.000100002258,6.487037724611,33.840445269017,-
 0.01355448582,0.997914884463,0.010186966434,1.000301119972),('object',3,
 0.005535055351,7.497186540633,0.028763765938,0.006383624927,3,0,
 101.490774907749,0.005535055351,6.498248342314,33.833641404806,-
 0.002343868116,0.999639437756,0.003383102223,1.000100002258,
 6.487037724611,33.840445269017,-0.01355448582,0.997914884463,
 0.010186966434,1.000301119972),('overrides',7,0.012915129151,
 6.274794119296,0.056172492558,0.012466522099,7,0,236.811808118081,
 0.012915129151,6.500811783992,33.833641404806,0.000219573562,
 1.000033777471,0.003383102223,1.000100002258,6.484792617912,
 33.854205607477,-0.015799592518,0.997569514899,0.023947304894,
 1.000707866451),('parser',9,0.016605166052,5.912224039912,0.068048658334
 ,0.015102233572,9,0,304.472324723247,0.016605166052,6.501528263776,
 33.833641404806,0.000936053346,1.000143995088,0.003383102223,
 1.000100002258,6.486369814039,33.861163227017,-0.014222396391,
 0.997812138351,0.030904924434,1.000913529071),('path',3,0.005535055351,
 7.497186540633,0.028763765938,0.006383624927,3,0,101.490774907749,
 0.005535055351,6.498248342314,33.833641404806,-0.002343868116,
 0.999639437756,0.003383102223,1.000100002258,6.487037724611,
 33.840445269017,-0.01355448582,0.997914884463,0.010186966434,
 1.000301119972),('plugin',4,0.007380073801,7.082149041354,0.036228572991
 ,0.008040310929,4,0,135.321033210332,0.007380073801,6.499154488332,
 33.833641404806,-0.001437722098,0.999778832135,0.003383102223,
 1.000100002258,6.485581689024,33.843866171004,-0.015010521406,
 0.997690899395,0.013607868421,1.000402239566),('print',5,0.009225092251,
 6.760220946467,0.043227196393,0.009593535458,5,0,169.151291512915,
 0.009225092251,6.499828292355,33.833641404806,-0.000763918075,
 0.999882484849,0.003383102223,1.000100002258,6.484804047285,
 33.84729981378,-0.015788163145,0.997571273103,0.017041511197,
 1.000503735769),('re',3,0.005535055351,7.497186540633,0.028763765938,
 0.006383624927,3,0,101.490774907749,0.005535055351,6.498248342314,
 33.833641404806,-0.002343868116,0.999639437756,0.003383102223,
 1.000100002258,6.487037724611,33.840445269017,-0.01355448582,
 0.997914884463,0.010186966434,1.000301119972),('read_text',6,
 0.011070110701,6.497186540633,0.049854315855,0.011064311054,6,0,
 202.981549815498,0.011070110701,6.500365249944,33.833641404806,-
 0.000226960486,0.999965086183,0.003383102223,1.000100002258,
 6.484570482703,33.850746268657,-0.016021727727,0.997535343364,
 0.020487966074,1.00060561069),('readme',3,0.005535055351,7.497186540633,
 0.028763765938,0.006383624927,3,0,101.490774907749,0.005535055351,
 6.498248342314,33.833641404806,-0.002343868116,0.999639437756,
 0.003383102223,1.000100002258,6.487037724611,33.840445269017,-
 0.01355448582,0.997914884463,0.010186966434,1.000301119972),('report',27
 ,0.049815498155,4.32726153919,0.149418056562,0.033160777087,27,0,
 913.416974169742,0.049815498155,6.504561914189,33.833641404806,
 0.003969703759,1.000610668018,0.003383102223,1.000100002258,
 6.540813399154,33.895145631068,0.040221188723,1.006187311467,
 0.064887328485,1.001918026398),('root',9,0.016605166052,5.912224039912,
 0.068048658334,0.015102233572,9,0,304.472324723247,0.016605166052,
 6.501528263776,33.833641404806,0.000936053346,1.000143995088,
 0.003383102223,1.000100002258,6.486369814039,33.861163227017,-
 0.014222396391,0.997812138351,0.030904924434,1.000913529071),('run_sh',3
 ,0.005535055351,7.497186540633,0.028763765938,0.006383624927,3,0,
 101.490774907749,0.005535055351,6.498248342314,33.833641404806,-
 0.002343868116,0.999639437756,0.003383102223,1.000100002258,
 6.487037724611,33.840445269017,-0.01355448582,0.997914884463,
 0.010186966434,1.000301119972),('runbook',3,0.005535055351,
 7.497186540633,0.028763765938,0.006383624927,3,0,101.490774907749,
 0.005535055351,6.498248342314,33.833641404806,-0.002343868116,
 0.999639437756,0.003383102223,1.000100002258,6.487037724611,
 33.840445269017,-0.01355448582,0.997914884463,0.010186966434,
 1.000301119972),('sdf',5,0.009225092251,6.760220946467,0.043227196393,
 0.009593535458,5,0,169.151291512915,0.009225092251,6.499828292355,
 33.833641404806,-0.000763918075,0.999882484849,0.003383102223,
 1.000100002258,6.484804047285,33.84729981378,-0.015788163145,
 0.997571273103,0.017041511197,1.000503735769),('sdf_seeds',5,
 0.009225092251,6.760220946467,0.043227196393,0.009593535458,5,0,
 169.151291512915,0.009225092251,6.499828292355,33.833641404806,-
 0.000763918075,0.999882484849,0.003383102223,1.000100002258,
 6.484804047285,33.84729981378,-0.015788163145,0.997571273103,
 0.017041511197,1.000503735769),('search_one',9,0.016605166052,
 5.912224039912,0.068048658334,0.015102233572,9,0,304.472324723247,
 0.016605166052,6.501528263776,33.833641404806,0.000936053346,
 1.000143995088,0.003383102223,1.000100002258,6.486369814039,
 33.861163227017,-0.014222396391,0.997812138351,0.030904924434,
 1.000913529071),('seed_default',8,0.014760147601,6.082149041354,
 0.062226191288,0.01381003679,8,0,270.642066420664,0.014760147601,
 6.501194050342,33.833641404806,0.000601839912,1.000092582321,
 0.003383102223,1.000100002258,6.485407912286,33.857677902622,-
 0.015184298145,0.997664166948,0.027419600039,1.000810505193),(
 'seeds_match',6,0.011070110701,6.497186540633,0.049854315855,
 0.011064311054,6,0,202.981549815498,0.011070110701,6.500365249944,
 33.833641404806,-0.000226960486,0.999965086183,0.003383102223,
 1.000100002258,6.484570482703,33.850746268657,-0.016021727727,
 0.997535343364,0.020487966074,1.00060561069),('self',6,0.011070110701,
 6.497186540633,0.049854315855,0.011064311054,6,0,202.981549815498,
 0.011070110701,6.500365249944,33.833641404806,-0.000226960486,
 0.999965086183,0.003383102223,1.000100002258,6.484570482703,
 33.850746268657,-0.016021727727,0.997535343364,0.020487966074,
 1.00060561069),('sorted',3,0.005535055351,7.497186540633,0.028763765938,
 0.006383624927,3,0,101.490774907749,0.005535055351,6.498248342314,
 33.833641404806,-0.002343868116,0.999639437756,0.003383102223,
 1.000100002258,6.487037724611,33.840445269017,-0.01355448582,
 0.997914884463,0.010186966434,1.000301119972),('str',21,0.038745387454,
 4.689831618575,0.125951318889,0.027952736808,21,0,710.435424354244,
 0.038745387454,6.503877208263,33.833641404806,0.003284997833,
 1.000505338241,0.003383102223,1.000100002258,6.516569242735,
 33.873320537428,0.015977032305,1.002457781043,0.043062234845,
 1.001272891104),('suction',7,0.012915129151,6.274794119296,
 0.056172492558,0.012466522099,7,0,236.811808118081,0.012915129151,
 6.500811783992,33.833641404806,0.000219573562,1.000033777471,
 0.003383102223,1.000100002258,6.484792617912,33.854205607477,-
 0.015799592518,0.997569514899,0.023947304894,1.000707866451),('tag',5,
 0.009225092251,6.760220946467,0.043227196393,0.009593535458,5,0,
 169.151291512915,0.009225092251,6.499828292355,33.833641404806,-
 0.000763918075,0.999882484849,0.003383102223,1.000100002258,
 6.484804047285,33.84729981378,-0.015788163145,0.997571273103,
 0.017041511197,1.000503735769),('text',19,0.035055350554,4.83422152791,
 0.11746441591,0.026069214131,19,0,642.774907749077,0.035055350554,
 6.503603398187,33.833641404806,0.003011187757,1.000463217451,
 0.003383102223,1.000100002258,6.509647672375,33.866156787763,
 0.009055461944,1.001393021074,0.03589848518,1.001061135415),('torque',6,
 0.011070110701,6.497186540633,0.049854315855,0.011064311054,6,0,
 202.981549815498,0.011070110701,6.500365249944,33.833641404806,-
 0.000226960486,0.999965086183,0.003383102223,1.000100002258,
 6.484570482703,33.850746268657,-0.016021727727,0.997535343364,
 0.020487966074,1.00060561069),('track_bounds',3,0.005535055351,
 7.497186540633,0.028763765938,0.006383624927,3,0,101.490774907749,
 0.005535055351,6.498248342314,33.833641404806,-0.002343868116,
 0.999639437756,0.003383102223,1.000100002258,6.487037724611,
 33.840445269017,-0.01355448582,0.997914884463,0.010186966434,
 1.000301119972),('type',5,0.009225092251,6.760220946467,0.043227196393,
 0.009593535458,5,0,169.151291512915,0.009225092251,6.499828292355,
 33.833641404806,-0.000763918075,0.999882484849,0.003383102223,
 1.000100002258,6.484804047285,33.84729981378,-0.015788163145,
 0.997571273103,0.017041511197,1.000503735769),('value',3,0.005535055351,
 7.497186540633,0.028763765938,0.006383624927,3,0,101.490774907749,
 0.005535055351,6.498248342314,33.833641404806,-0.002343868116,
 0.999639437756,0.003383102223,1.000100002258,6.487037724611,
 33.840445269017,-0.01355448582,0.997914884463,0.010186966434,
 1.000301119972),('values',3,0.005535055351,7.497186540633,0.028763765938
 ,0.006383624927,3,0,101.490774907749,0.005535055351,6.498248342314,
 33.833641404806,-0.002343868116,0.999639437756,0.003383102223,
 1.000100002258,6.487037724611,33.840445269017,-0.01355448582,
 0.997914884463,0.010186966434,1.000301119972),('warnings',4,
 0.007380073801,7.082149041354,0.036228572991,0.008040310929,4,0,
 135.321033210332,0.007380073801,6.499154488332,33.833641404806,-
 0.001437722098,0.999778832135,0.003383102223,1.000100002258,
 6.485581689024,33.843866171004,-0.015010521406,0.997690899395,
 0.013607868421,1.000402239566),('world',3,0.005535055351,7.497186540633,
 0.028763765938,0.006383624927,3,0,101.490774907749,0.005535055351,
 6.498248342314,33.833641404806,-0.002343868116,0.999639437756,
 0.003383102223,1.000100002258,6.487037724611,33.840445269017,-
 0.01355448582,0.997914884463,0.010186966434,1.000301119972)])
EXPECTED_SUMMARY=[0.243542435424,4.106060606061,3.0,4.26624804248]
EXPECTED_BANDS={'above_mean':['ParseError','Path','add','add_argument',
 'args','belt_default','book','bounds','c','caps','checks','close',
 'default','dict','doc','doc_seeds','efforts','elem','exc','float','get',
 'group','int','list','overrides','parser','print','read_text','report',
 'root','sdf','sdf_seeds','search_one','seed_default','seeds_match',
 'self','str','suction','tag','text','torque','type'],'at_mean':[],
 'below_mean':['ArgumentParser','ET','Exception','I','Match','OSError',
 'Report','TOL','ValueError','__doc__','__file__','__name__','a','abs',
 'action','all','append','argparse','argv','b','belt','belt_mm',
 'book_seeds','bool','check','dataclass','default_factory','defaults',
 'description','detail','dumps','e','encoding','ensure_ascii','exit',
 'failed','failures','field','findtext','flags','floats','fromstring',
 'help','high','indent','isfinite','iter','json','len','low','main',
 'match','math','name','object','parent','parse_args','parse_readme',
 'parse_run_sh','parse_runbook','parse_world','path','pattern','plugin',
 'property','re','readme','resolve','run_checks','run_sh','runbook','s',
 'search','seed','seed_values','set','sorted','splitlines','status',
 'strict','strip','sum','sys','track_bounds','tuple','value','values',
 'warnings','what','world']}
EXPECTED_BAND_COUNTS={'above_mean':42,'at_mean':0,'below_mean':90}
EXPECTED_TOP_SHARES=[0.049815498155,0.19557195572,0.291512915129]
EXPECTED_TOP10=[(1,'report',27),(2,'float',22),(3,'str',21),(4,'text',19)
 ,(5,'add',17),(6,'int',14),(7,'group',11),(8,'ParseError',9),(9,'Path',9
 ),(10,'args',9)]
EXPECTED_BOTTOM10=[(1,'ArgumentParser',1),(2,'Exception',1),(3,'I',1),(4,
 'Match',1),(5,'OSError',1),(6,'ValueError',1),(7,'__doc__',1),(8,
 '__file__',1),(9,'__name__',1),(10,'abs',1)]
EXPECTED_FOF={1:31,2:32,3:19,4:8,5:13,6:7,7:6,8:3,9:6,11:1,14:1,17:1,19:1
 ,21:1,22:1,27:1}
EXPECTED_FIRST10=['TOL','dataclass','Report','checks','list','dict','str'
 ,'str','field','default_factory']
EXPECTED_LAST10=['failures','report','warnings','report','failed',
 'failed','__name__','exit','sys','main']
EXPECTED_SHA256=(
 "2219adf820e46b3e51140784e94f7bc56d368ef4f3aa2d52d40236db2a25c614")
EXPECTED_DOC_ANCHORS=[]
EXPECTED_DOC_OCCURRENCES=0
