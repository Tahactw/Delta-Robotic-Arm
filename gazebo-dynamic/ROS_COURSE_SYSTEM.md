# ROS course system (ros-course-system-A)

Playlist: PLNWNEEf8BvG64FVZT4IdieI1PuYnHkUrt
"Jazzy - Beginners - ROS 2 Fundamentals", Automatic Addison, 22 videos,
public, last updated 2025-05-29 (checked 2026-12-27).
URL: https://www.youtube.com/playlist?list=PLNWNEEf8BvG64FVZT4IdieI1PuYnHkUrt

First videos: 1 DM77KkIJsik package, 2 jsVEhmXSTgc Python publisher,
3 EhrfyzBjCD0 Python subscriber, 4 EGLLMJPkzUQ C++ publisher,
5 jABgxqDxcMA C++ subscriber.

## Tool shortlist (research only; nothing downloaded/installed/run)

- yt-dlp/yt-dlp — Unlicense, actively maintained (pushed 2026-12-26).
  Watch/extract route: `--flat-playlist --print` for playlist index/id/title,
  `-J --skip-download` for metadata/chapters, `--skip-download
  --write-subs --write-auto-subs` for captions. Use metadata/captions only;
  no unauthorized video downloading.
- jdepoix/youtube-transcript-api — MIT, maintained (pushed 2026-12-03).
  Transcript/subtitles per video ID, no API key, auto captions supported.
  Route: list transcripts, fetch with timestamps, summarize steps.
- YouTube Data API v3 (official) — playlistItems.list for order/titles if a
  key/quota is available; captions download needs OAuth/owner rights, so it
  does not replace the transcript route above.
- Browser transcript panel — zero-install fallback used for this report.

Rejected: youtube-dl (superseded by yt-dlp), hosted transcript APIs
(paid/third-party, only if open route is IP-blocked and Dash approves),
any downloader use that violates YouTube ToS/copyright.

## Video 2 steps (jsVEhmXSTgc, Python publisher, summary)

Chapters: 0:00 intro, 0:15 prerequisites, 0:41 vocabulary, 4:00 code,
30:42 __init__.py, 32:00 README, 36:33 package.xml, 41:07 CMakeLists,
59:37 build, 1:02:00 run, 1:04:21 commands. Transcript available
(auto-generated; normalize rclpy/ROS 2 spellings).

1. Start from video 1 package ros2_fundamentals_examples on Jazzy.
2. Vocabulary: publisher/subscriber, typed messages, topics with leading /.
3. Create same-named Python subfolder; add py_minimal_publisher.py.
4. Shebang + header docstring: node, /py_example_topic, std_msgs/String.
5. Import rclpy, Node, String. Class MinimalPublisher(Node), node name
   minimal_py_publisher.
6. create_publisher(String, /py_example_topic, 10); 0.5 s timer;
   counter i=0. Callback publishes "Hello World: i", logs, increments.
7. main: rclpy.init, spin, destroy_node, rclpy.shutdown; __main__ guard.
8. Add __init__.py; package README with prerequisites.
9. package.xml: metadata, Apache-2.0, ament_cmake(_python), rclpy,
   rclcpp, std_msgs.
10. CMakeLists: find deps, ament_python_install_package, install script
    to lib/${PROJECT_NAME}, placeholder C++ executables for later videos.
11. colcon build, fix errors, source setup. ros2 run
    ros2_fundamentals_examples py_minimal_publisher.py; logs every 0.5 s.
12. Verify: ros2 topic list/echo/hz (~2 Hz)/info, ros2 node list/info,
    rqt_graph, Ctrl+C.

Delta mapping: same pattern as delta_bridge publisher; topic/message/timer
discipline transfers, Delta contracts in SPEC.md stay authoritative.

Signed: Agent 2 (A2), 2026-12-27 Cairo.
