[app]
title = N-Body Gravity Simulator
package.name = nbodygravity
package.domain = org.anton4ik837
source.dir = .
source.include_exts = py,png,jpg,json
version = 0.1.0
requirements = python3,kivy,charset-normalizer==2.1.1
orientation = landscape
fullscreen = 1
android.permissions =
android.api = 35
android.skip_update = True
android.minapi = 24
android.ndk = 27c
android.archs = arm64-v8a
android.accept_sdk_license = True
android.allow_backup = False
p4a.bootstrap = sdl2
p4a.branch = develop
[buildozer]
log_level = 2
warn_on_root = 1