"""Mocked tests for make_assets.py (#267). Never runs ffmpeg/ffprobe."""
import importlib.util, json, os, sys, tempfile, unittest
from unittest import mock
spec=importlib.util.spec_from_file_location("make_assets",os.path.join(os.path.dirname(__file__),"..","scripts","make_assets.py"))
ma=importlib.util.module_from_spec(spec); sys.modules["make_assets"]=ma; spec.loader.exec_module(ma)
class TestMakeAssets(unittest.TestCase):
    def test_probe_parsing_mocked(self):
        out=json.dumps({"streams":[{"width":1280,"height":720,"codec_name":"h264","duration":"40.0"}]})
        with mock.patch.object(ma.subprocess,"run",return_value=mock.Mock(stdout=out)) as run:
            info=ma.probe("x.mp4")
        self.assertEqual((info["width"],info["duration"]),(1280,"40.0"))
        self.assertEqual(run.call_args[0][0][0],"ffprobe")
    def run_main(self,events=None):
        with tempfile.TemporaryDirectory() as d:
            os.makedirs(os.path.join(d,"results"))
            video=os.path.join(d,"results","delta_gazebo.mp4"); open(video,"w").close()
            if events is not None:
                json.dump({"events":events},open(os.path.join(d,"results","run_result.json"),"w"))
            grabs=[]
            with mock.patch.object(ma,"ROOT",d), mock.patch.object(ma,"VIDEO",video), \
                 mock.patch.object(ma,"OUT",os.path.join(d,"results","assets")), \
                 mock.patch.object(ma,"probe",return_value={"width":1280,"height":720,"codec_name":"h264","duration":"40.0"}), \
                 mock.patch.object(ma,"grab",side_effect=lambda t,name: grabs.append((round(t,2),name)) or name), \
                 mock.patch.object(ma.subprocess,"run",return_value=mock.Mock()):
                ma.main()
            return grabs
    def test_event_moments(self):
        grabs=self.run_main(events=[{"t":4.0},{"t":28.0}])
        self.assertEqual(grabs,[(5.2,"still_pick.png"),(22.0,"still_carry.png"),(32.5,"still_place.png")])
    def test_duration_fallback(self):
        grabs=self.run_main(events=None)
        self.assertEqual(grabs,[(10.0,"still_pick.png"),(20.0,"still_carry.png"),(34.0,"still_place.png")])
    def test_missing_video(self):
        with mock.patch.object(ma,"VIDEO","/nonexistent/delta_gazebo.mp4"):
            with self.assertRaises(SystemExit): ma.main()
if __name__=="__main__": unittest.main(verbosity=2)
