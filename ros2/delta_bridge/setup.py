import glob
import os

from setuptools import find_packages, setup

setup(
    name="delta_bridge",
    version="0.1.0",
    packages=find_packages(),
    data_files=[("share/ament_index/resource_index/packages",
                 ["resource/delta_bridge"]),
                ("share/delta_bridge", ["package.xml"]),
                (os.path.join("share", "delta_bridge", "launch"),
                 glob.glob("launch/*.launch.py"))],
    install_requires=["setuptools"],
    zip_safe=True,
    maintainer="Agent 4, Squad 1",
    maintainer_email="agent4@squad1",
    description="ROS2 to Gazebo transport bridge for the Delta robot (#85).",
    license="Apache-2.0",
    entry_points={"console_scripts": [
        "bridge_node = delta_bridge.bridge_node:main"]},
)
