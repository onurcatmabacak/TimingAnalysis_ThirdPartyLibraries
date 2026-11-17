# qpo/base

Pinned Python 3.12 stack shared by every tool image:

- numpy 1.26.4
- scipy 1.17.1
- astropy 7.2.3
- matplotlib 3.9.2
- build-essential (for libwwz/celerite2 wheels)

No QPO tool is installed here.  Each `Tools/<tool>/Dockerfile` adds only that
tool's dependency, so the image layer is small and the tool version is explicit.
