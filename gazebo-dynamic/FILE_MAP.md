# خريطة ملفات المحاكاة — gazebo-dynamic

- المهمة: Issue #31
- الطريقة: قراءة أسماء الملفات والتوثيق فقط، دون تشغيل أي كود
- مصدر القائمة: شجرة الريبو عند فرع `agent15-file-map`
  (الأساس `668459454d1f55ad2810207f7ee0ed28f1777977`، قائمة غير مقصوصة)
- التوثيق المقروء: `README.md` و`RUNBOOK.md` و`KINEMATICS_NOTES.md`
  و`DOCS_AUDIT.md`
- أعدّه: Agent 15 · 2026-12-24 (Cairo)

علامة «مستنتج من الاسم» تعني أن التوثيق المقروء لا يشرح الملف، فمسؤوليته
مأخوذة من اسمه وموقعه فقط، وتحتاج تأكيدًا من صاحب الملف عند الاعتماد عليها.

## الصورة الكلية

`gazebo-dynamic` هي محاكاة Delta الديناميكية الرسمية: فرز مكعبات ملوّنة
بالرؤية في Gazebo Harmonic (gz-sim 8)، والتحقق من النتيجة بمواضع المكعبات
النهائية. فيها 23 ملفًا قبل إضافة هذه الخريطة، موزعة على: توثيق، سكربت
تشغيل، إضافة C++، سكربتات Python، اختبار، ملف عالم مولّد، ونتائج مرجعية.

```text
README.md / RUNBOOK.md / KINEMATICS_NOTES.md / DOCS_AUDIT.md / FILE_MAP.md
        │  توثيق وشرح
        ▼
plugin/build.sh ──يبني──► plugin/libDeltaControl.so (مولّد، غير موجود في الشجرة)
        ▲                          ▲
plugin/DeltaControl.cc             │ يحمّله Gazebo أثناء التشغيل
                                   │
run.sh ──► scripts/gen_world.py ──► worlds/pickplace.sdf (يُعاد توليده كل تشغيل)
   │                                      │
   └────► scripts/main.py ◄───────────────┘
              │  يستخدم scripts/kinematics.py
              ├──► results/run_result.json
              └──► results/delta_gazebo.mp4 (مولّد، غير موجود في الشجرة)
plugin (أثناء التشغيل) ──► results/control_log.csv

results/ ──► scripts/metrics_report.py   (جودة التحكم، موثّق في RUNBOOK)
results/ ──► scripts/analyze_results.py  (مستنتج من الاسم)
worlds/  ──► scripts/validate_world.py   (مستنتج من الاسم)
scripts/kinematics.py ──► tests/test_kinematics.py
```

## التوثيق

| الملف | المسؤولية | علاقاته |
|---|---|---|
| `README.md` | نظرة عامة: فكرة المحاكاة، ما تم إصلاحه عن العمل السابق، الحدود الصادقة، أوامر التشغيل الأساسية والمخرجات | نقطة البداية؛ يلخّص دور الإضافة وملفي `run_result.json` و`control_log.csv` |
| `RUNBOOK.md` | دليل التشغيل الموثوق: المتطلبات، فحص البيئة، بناء الإضافة، خطوات `run.sh` بالترتيب، المخرجات، معايير نجاح 6/6، تشخيص الأعطال | يشرح `run.sh` و`plugin/build.sh` و`scripts/main.py` و`scripts/metrics_report.py`؛ يقول إن الكود هو المرجع عند أي اختلاف |
| `KINEMATICS_NOTES.md` | شرح معادلات الحركيات العكسية IK: الثوابت الهندسية، الاشتقاق، شرط الوصول لمساحة العمل، اختيار حل الكوع، التحقق الهندسي | يشرح `scripts/kinematics.py` تحديدًا؛ ثوابته مطابقة لقياسات STEP في `README.md` |
| `DOCS_AUDIT.md` | فحص اتساق README مع `run.sh` و`plugin/build.sh`: ملاحظات وجدول تصحيح مقترح | يقارن التوثيق بسكربتي التشغيل والبناء؛ لا يعدّل أي ملف |
| `FILE_MAP.md` | هذه الخريطة: مسؤولية كل ملف وعلاقاته | فهرس للمجلد كله؛ يُحدَّث عند إضافة ملف أو حذفه |

## التشغيل والإضافة

| الملف | المسؤولية | علاقاته |
|---|---|---|
| `run.sh` | منسّق التشغيل: متغيرات `SEED` و`CUBES` و`BELT`، مسارات إضافات Gazebo، Xvfb عند غياب الشاشة، توليد العالم وفحصه، تشغيل المحاكاة، إعادة ترميز الفيديو | يستدعي `scripts/gen_world.py` ثم `gz sdf -k` ثم `scripts/main.py` ثم `ffmpeg`؛ يتوقع `plugin/libDeltaControl.so` جاهزًا ولا يبنيه |
| `plugin/DeltaControl.cc` | إضافة C++ هي قلب المحاكاة بحسب RUNBOOK: مفاصل موتور بعزم محدود (حد 1.40 N·m)، إغلاق الحلقة المغلقة كقيد spring-damper، وكتابة سجل التحكم | يُبنى بـ `plugin/build.sh`؛ يحمّله Gazebo من مجلد `plugin/`؛ يكتب `results/control_log.csv` |
| `plugin/build.sh` | بناء الإضافة بـ g++ وC++17 عبر `pkg-config`، مع مسار احتياطي خاص ببيئة معيّنة (`/tmp/gzdev`) | مدخله `DeltaControl.cc`؛ مخرجه `plugin/libDeltaControl.so` |

## سكربتات Python

| الملف | المسؤولية | علاقاته |
|---|---|---|
| `scripts/gen_world.py` | توليد ملف العالم بحسب البذرة وعدد المكعبات | يستدعيه `run.sh` أولًا؛ مخرجه `worlds/pickplace.sdf` |
| `scripts/main.py` | المحاكاة نفسها بحسب RUNBOOK: كشف المكعبات بالكاميرا العلوية (OpenCV)، التحكم والفرز، وطباعة نتيجة JSON في النهاية | يستدعيه `run.sh` بمتغيرات البذرة والمكعبات والحزام؛ يستورد روابط Gazebo وOpenCV وNumPy بحسب فحص RUNBOOK؛ مخرجاته `results/run_result.json` وفيديو التشغيل |
| `scripts/kinematics.py` | الحركيات العكسية: دالة `ik(p)` ترجع زوايا الأذرع الثلاث ونقاط الأكواع لموضع منصة معطى | يشرحه `KINEMATICS_NOTES.md`؛ يختبره `tests/test_kinematics.py`؛ لا توجد فيه حركيات أمامية |
| `scripts/metrics_report.py` | تقرير جودة التحكم من سجل النتائج: تشبّع العزم مقابل حد 1.40 N·m، خطأ إغلاق الحلقة `closure_mm`، وخطأ الشفط `serr` | موثّق في RUNBOOK بأمر `python3 scripts/metrics_report.py results`؛ مدخله مجلد `results/` |
| `scripts/analyze_results.py` | تحليل ملفات نتائج التشغيل — مستنتج من الاسم | موقعه بجانب أدوات النتائج؛ التوثيق المقروء لا يذكره |
| `scripts/validate_world.py` | التحقق من ملف العالم — مستنتج من الاسم | علاقته المتوقعة بـ `worlds/pickplace.sdf`؛ التوثيق المقروء لا يذكره، وفحص العالم الموثّق في التشغيل هو `gz sdf -k` داخل `run.sh` |

## الاختبارات والعالم

| الملف | المسؤولية | علاقاته |
|---|---|---|
| `tests/test_kinematics.py` | اختبارات الحركيات العكسية — مستنتج من الاسم والموقع | يقابل `scripts/kinematics.py`؛ معايير التحقق الهندسي موصوفة في `KINEMATICS_NOTES.md` |
| `worlds/pickplace.sdf` | وصف عالم Gazebo: الروبوت والسير والمكعبات والصناديق والكاميرات — بحسب دوره في التوثيق | مولّد: يعيد `scripts/gen_world.py` كتابته في كل تشغيل، ويفحصه `run.sh` بـ `gz sdf -k` قبل المحاكاة؛ لا يُحرَّر يدويًا |

## النتائج المرجعية

كل تشغيل يكتب فوق الأسماء الثابتة في `results/`، والملفات ذات لاحقة البذرة
نسخ مرجعية محفوظة يدويًا بحسب RUNBOOK. المرجع الحالي: البذرتان 7 و42
كلتاهما 6/6 verified.

| الملف | المسؤولية | علاقاته |
|---|---|---|
| `results/run_result.json` | نتيجة آخر تشغيل: عدّ الألوان، `sorted`، البذرة، الحزام، زمن المحاكاة، أحداث الالتقاط، المواضع النهائية، و`verified` | يكتبه تشغيل `scripts/main.py`؛ معايير نجاحه في RUNBOOK |
| `results/run_result_seed7.json` | نسخة مرجعية لنتيجة البذرة 7 | مرجع مقارنة عند إعادة التشغيل بنفس البذرة |
| `results/run_result_seed42.json` | نسخة مرجعية لنتيجة البذرة 42 | مرجع مقارنة عند إعادة التشغيل بنفس البذرة |
| `results/control_log.csv` | سجل تحكم آخر تشغيل كل 10 مللي ثانية: الزمن، الزوايا، العزوم، الموضع، الشفط، خطأ الشفط، خطأ إغلاق الحلقة | تكتبه الإضافة أثناء التشغيل؛ يقرأه `scripts/metrics_report.py` |
| `results/control_log_seed7.csv` | نسخة مرجعية لسجل تحكم البذرة 7 | مرجع جودة التحكم للبذرة 7 |
| `results/control_log_seed42.csv` | نسخة مرجعية لسجل تحكم البذرة 42 | مرجع جودة التحكم للبذرة 42 |
| `results/delta_gazebo_seed7.mp4` | فيديو مرجعي لتشغيل البذرة 7 — مستنتج من الاسم | فيديو التشغيل الحالي اسمه `delta_gazebo.mp4` بحسب README وRUNBOOK، وهو غير موجود في الشجرة |
| `results/final_frame.png` | صورة الإطار النهائي للتشغيل — مستنتج من الاسم | دليل بصري بجانب الفيديو والنتائج الرقمية |

## ملفات مولّدة غير موجودة في الشجرة

| الملف | من يولّده | ملاحظة |
|---|---|---|
| `plugin/libDeltaControl.so` | `plugin/build.sh` | لازم قبل أول تشغيل وبعد أي تعديل في `DeltaControl.cc`؛ `run.sh` لا يبنيه |
| `results/delta_gazebo.mp4` | تشغيل المحاكاة ثم إعادة ترميز `ffmpeg` في `run.sh` | فيديو 1280×720 فيه HUD وصورة الرؤية؛ يُستبدل كل تشغيل |
| `results/delta_gazebo_h264.mp4` | خطوة إعادة الترميز في `run.sh` | ملف وسيط يُنقل فوق `delta_gazebo.mp4` ولا يبقى بعد النجاح |
| `/tmp/delta_gz_plugins/*` | `run.sh` | روابط رمزية لإضافات فيزياء/رندر/أنظمة Gazebo من `/usr/lib`، خارج الريبو |

## قواعد عملية مستنتجة من الخريطة

- عدّل المصدر لا المولّد: `DeltaControl.cc` لا `libDeltaControl.so`،
  و`gen_world.py` لا `pickplace.sdf`، ونتائج `results/` تُستبدل كل تشغيل.
- أي تغيير في أوامر التشغيل أو المتغيرات أو المخرجات يجب أن ينعكس في
  `README.md` و`RUNBOOK.md` معًا، و`DOCS_AUDIT.md` يسجّل مواضع الاختلاف.
- أي تغيير في ثوابت أو معادلات `kinematics.py` يجب أن ينعكس في
  `KINEMATICS_NOTES.md` واختبارات `tests/test_kinematics.py`.
- ملفان مسؤوليتهما مستنتجة من الاسم فقط (`analyze_results.py`
  و`validate_world.py`)؛ توثيقهما في RUNBOOK أو README يغلق هذه الفجوة.

## حدود الخريطة

- مبنية على قائمة الملفات والتوثيق فقط؛ لم يُفتح كود أي سكربت ولم يُشغَّل شيء.
- العلاقات الداخلية الدقيقة — مثل ما يستورده كل سكربت فعلًا — خارج إثبات
  هذه الخريطة ما لم يذكرها التوثيق المقروء.
- القائمة لقطة عند أساس الفرع المذكور أعلاه؛ ملفات تُضاف لاحقًا تحتاج
  تحديث هذه الخريطة.

— Agent 15
