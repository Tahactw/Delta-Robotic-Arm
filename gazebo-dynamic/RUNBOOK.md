# Runbook — تشغيل `gazebo-dynamic` بشكل موثوق

دليل عملي لتشغيل المحاكاة الديناميكية الرسمية (canonical) لذراع Delta:
فرز مكعبات ملوّنة بالرؤية في Gazebo Harmonic، والتحقق من النتيجة
بمواضع المكعبات النهائية — مش بعدّ المحاولات.

> الأوامر اللي في الدليل ده متحققة مقابل `run.sh` و`plugin/build.sh`
> و`README.md` في نفس المجلد. لو حاجة اختلفت، الكود هو المرجع.

## 1) المتطلبات

- Ubuntu 24.04.
- Gazebo Harmonic (gz-sim 8) — خطوات التثبيت:
  <https://gazebosim.org/docs/harmonic/install_ubuntu>
- حزم إضافية:

  ```bash
  sudo apt install python3-gz-sim8 python3-gz-transport13 \
    python3-gz-msgs10 python3-opencv xvfb ffmpeg libgz-sim8-dev
  ```

  `libgz-sim8-dev` مطلوبة لبناء الـplugin؛ الباقي للتشغيل والفيديو.

## 2) فحص البيئة قبل التشغيل (Preflight)

شغّل الفحوصات دي من جذر الريبو. كلها لازم تنجح قبل ما تبدأ؛ لو واحدة
وقعت، صلّحها الأول بدل ما تكتشف المشكلة في نص التشغيل:

```bash
cd gazebo-dynamic

# الأدوات الأساسية موجودة؟
command -v gz Xvfb ffmpeg g++ pkg-config python3

# مكتبات Gazebo متعرّفة لـ pkg-config؟ (شرط بناء الـplugin الطبيعي)
pkg-config --exists gz-sim8 && echo "gz-sim8 OK"

# روابط بايثون اللي scripts/main.py بيستوردها فعلًا
python3 -c "import cv2, numpy; from gz.transport13 import Node; from gz.sim8 import Server; print('python imports OK')"
```

ملاحظات:

- `run.sh` بيظبط `LIBGL_ALWAYS_SOFTWARE=1` افتراضيًا وبيشغّل Xvfb
  على `:99` لو مفيش `DISPLAY`، فالتشغيل headless مدعوم من غير إعداد
  إضافي.
- `run.sh` كمان بيعمل روابط رمزية لمكتبات gz-physics/gz-rendering/
  gz-sim من `/usr/lib` في `/tmp/delta_gz_plugins` وبيظبط
  `GZ_SIM_PHYSICS_ENGINE_PATH` و`GZ_RENDERING_PLUGIN_PATH` و
  `GZ_SIM_SYSTEM_PLUGIN_PATH` (الأخير شامل مجلد `plugin/`). لو
  المكتبات مش في `/usr/lib` أصلًا، الفحص اللي فوق هيبين ده بدري.

## 3) بناء الـplugin

```bash
cd gazebo-dynamic
./plugin/build.sh
ls -l plugin/libDeltaControl.so
```

النتيجة المتوقعة: سطر `built libDeltaControl.so` والملف موجود.

- المسار الطبيعي: `pkg-config` يلاقي `gz-sim8` ويتبني بـ g++
  ‏(C++17) من `plugin/DeltaControl.cc`.
- لو `pkg-config` ملقاش `gz-sim8`، السكربت بيقع على fallback خاص
  ببيئة معيّنة (هيدرز مستخرجة في `/tmp/gzdev`). ده مش مسار عام:
  على جهاز جديد، الحل الصح هو تثبيت `libgz-sim8-dev`، مش نسخ
  الـfallback.

الـplugin ده هو قلب المحاكاة: مفاصل موتور بعزم محدود
(حد صلب 1.40 N·m عند عمود الخرج)، وإغلاق الحلقة المغلقة
(loop closure) كقيد spring-damper، وهو اللي بيكتب
`results/control_log.csv`.

## 4) التشغيل

من داخل `gazebo-dynamic/`:

```bash
./run.sh                 # الافتراضي: SEED=7, CUBES=6, BELT=0.10
SEED=42 ./run.sh         # توزيع عشوائي مختلف للمكعبات
BELT=0.08 ./run.sh       # سرعة سير أبطأ (م/ث)
CUBES=6 SEED=7 BELT=0.10 ./run.sh   # كل المتغيرات صراحة
```

المتغيرات (من `run.sh`): `SEED` ‏(افتراضي 7)، `CUBES` ‏(افتراضي 6)،
`BELT` ‏(افتراضي 0.10 م/ث).

`run.sh` بينفّذ بالترتيب:

1. `python3 scripts/gen_world.py --seed "$SEED" --cubes "$CUBES"`
   — بيولّد `worlds/pickplace.sdf`.
2. `gz sdf -k worlds/pickplace.sdf` — تحقق من سلامة ملف العالم؛
   لو وقع، التشغيل بيقف هنا (`set -e`) وده مقصود.
3. `python3 scripts/main.py --seed "$SEED" --cubes "$CUBES" --belt "$BELT"`
   — المحاكاة نفسها: كشف بالكاميرا العلوية (OpenCV)، تحكم، فرز.
4. إعادة ترميز الفيديو بـ ffmpeg إلى H.264 ‏(`yuv420p` + faststart).
5. طباعة `Video: results/delta_gazebo.mp4`.

> تنبيه: كل تشغيل بيكتب فوق `worlds/pickplace.sdf` وملفات
> `results/` ‏(`run_result.json` و`control_log.csv` و
> `delta_gazebo.mp4`). لو عايز تحتفظ بنتيجة تشغيل معيّن، انسخها
> باسم فيه الـseed قبل التشغيل اللي بعده — زي الملفات المرجعية
> الموجودة أصلًا: `results/run_result_seed7.json` و
> `results/run_result_seed42.json` و`control_log_seed7.csv` و
> `control_log_seed42.csv`.

## 5) المخرجات المتوقعة

| الملف | المحتوى |
|---|---|
| `results/delta_gazebo.mp4` | فيديو 1280×720 فيه HUD وصورة الرؤية |
| `results/run_result.json` | نتيجة التشغيل: عدّ الألوان، `sorted`، `seed`، `belt`، زمن المحاكاة، أحداث الالتقاط، المواضع النهائية، و`verified` |
| `results/control_log.csv` | سجل كل 10 مللي ثانية: `t,q0,q1,q2,tau0,tau1,tau2,px,py,pz,suction,serr,closure_mm` |

في آخر التشغيل، `main.py` بيطبع JSON النتيجة كامل في الطرفية،
و`run.sh` بيطبع سطر `Video: ...`. غياب أيٍّ منهما معناه التشغيل
مكملش.

## 6) معايير النجاح: 6/6 verified

التشغيل ناجح لما **كل** اللي جاي يتحقق في `results/run_result.json`:

- `verified == 6` و`sorted == 6` و`cubes == 6`
  (أو `verified == sorted == CUBES` عمومًا).
- كل مكعب في `final` عنده `in_correct_box: true` — دي درجة
  محسوبة من الموضع النهائي الفعلي مقابل حدود الصندوق، مش من
  نية التحكم.
- `counts` مجموعها 6 (المرجعي: أحمر 2، أخضر 2، أزرق 2).
- `seed` و`belt` مطابقين للي طلبته في أمر التشغيل.

تحقق سريع:

```bash
python3 - <<'PY'
import json
r = json.load(open('results/run_result.json'))
assert r['verified'] == r['sorted'] == r['cubes'], r
assert all(v['in_correct_box'] for v in r['final'].values())
print(f"OK: {r['verified']}/{r['cubes']} verified, seed={r['seed']}, belt={r['belt']}")
PY
```

المرجع الحالي في الريبو: seeds ‏7 و42 الاتنين 6/6 verified
(`results/run_result_seed7.json` و`results/run_result_seed42.json`).

فحص جودة التحكم من السجل (اختياري بس مفيد):

```bash
python3 scripts/metrics_report.py results
```

بيبلّغ عن تشبّع العزم مقابل حد 1.40 N·m، وخطأ إغلاق الحلقة
`closure_mm` (متوسط وأقصى)، وخطأ الشفط `serr`. المرجعي على
seeds ‏7/42: تشبّع عزم ≈1% من العينات، ومتوسط خطأ إغلاق
≈0.28 مم وأقصاه ≈2.9 مم. انحراف كبير عن الأرقام دي إشارة
إن حاجة اتغيرت في البيئة أو الكود، حتى لو النتيجة 6/6.

## 7) تشخيص أعطال شائعة

| العرض | السبب المحتمل | الحل |
|---|---|---|
| `gz: command not found` | Gazebo Harmonic مش مثبّت أو مش في `PATH` | ثبّته حسب قسم المتطلبات، وأعد فحص البيئة |
| البناء يقع على fallback ‏`/tmp/gzdev` ويفشل | `libgz-sim8-dev` مش مثبّتة | `sudo apt install libgz-sim8-dev` ثم أعد `./plugin/build.sh` |
| `ModuleNotFoundError: No module named 'cv2'` أو `gz...` | حزم بايثون ناقصة | ثبّت `python3-opencv python3-gz-sim8 python3-gz-transport13 python3-gz-msgs10` |
| `gz sdf -k` يفشل ويوقف التشغيل | ملف العالم المولّد غير سليم | شغّل `python3 scripts/gen_world.py --seed 7 --cubes 6` لوحده وشوف الخطأ؛ متعدّلش `worlds/pickplace.sdf` يدويًا لأنه بيتولّد كل تشغيل |
| خطأ تحميل plugin / ‏`libDeltaControl.so` مش لاقيه | الـplugin مش مبني، أو اتبنى قبل تثبيت المكتبات | أعد `./plugin/build.sh` وتأكد من وجود `plugin/libDeltaControl.so`؛ `run.sh` بيضيف مجلد `plugin/` لـ`GZ_SIM_SYSTEM_PLUGIN_PATH` بنفسه |
| مفيش عرض / أخطاء rendering | بيئة headless من غير X | `run.sh` بيشغّل Xvfb تلقائيًا لو `DISPLAY` فاضي؛ تأكد إن `xvfb` مثبّت، وسيب `LIBGL_ALWAYS_SOFTWARE=1` الافتراضي |
| التشغيل يكمل بس `verified` أقل من 6 | مكعب وقع برّه صندوقه أو متلقطش | بص على `final` و`events` في `run_result.json` وعلى الفيديو؛ جرّب نفس الـseed تاني للتأكد إنه ثابت، وقارن `metrics_report.py` بالمرجع قبل ما تغيّر أي باراميتر |
| `ffmpeg` يفشل في آخر خطوة | ffmpeg ناقص أو الفيديو الخام متكتبش | تأكد من تثبيت `ffmpeg`؛ لو `results/delta_gazebo.mp4` مش موجود أصلًا، المشكلة قبل كده في `main.py` مش في الترميز |
| النتائج مختلفة عن المرجع لنفس الـseed | نسخة Gazebo/مكتبات مختلفة، أو كود اتغير | سجّل نسخ الحزم وقارن؛ متعتبرش اختلاف النتيجة نجاحًا لمجرد إن التشغيل «اشتغل» — المعيار هو قسم 6 |

## 8) حدود صادقة (مختصر)

من `README.md`: الشفط قوة spring-damper محدودة (8 N) مش محاكاة
هواء؛ إغلاق الحلقة قيد penalty وخطؤه مقاس ومسجّل؛ الشكل البصري
primitives بألوان حقيقية مش meshes الـSTEP، بينما الديناميكا
بكتل وهندسة حقيقية. الدليل ده للتشغيل الموثوق، مش لإخفاء الحدود دي.
