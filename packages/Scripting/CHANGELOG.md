# Scripting changelog

## 1.1.11 (2026-12-17)

* Rebuilt the kernel images on BusyBox 1.37.0-r35, which Alpine released after 1.1.10 (CVE-2026-124747, CVE-2026-38755, both High)

## 1.1.10 (2026-12-17)

* core#2760: Fixed the curl and Kerberos CVEs in the Octave image: libcurl 8.23.0 (was 8.18.0) and krb5 1.22.3 (was 1.21.3) close 13 Critical and 41 High findings; HTTPS `urlread`/`webread` work as before
* core#2764: Upgraded Julia's HTTP package to 2.17.1 (was 1.11.1), which closes 14 HTTP.jl advisories and drops MbedTLS. `HTTP.get`/`post`/`request` work as before; `HTTP.download` is gone (use `Downloads.download`), and `sslconfig`, `pool` and retry options are ignored. `using MbedTLS` in an old script header still loads
* core#2758: Upgraded the kernel gateway's own Python to 3.13.18 (was 3.11); Python scripts still run on 3.11
* GNU wget is no longer in the kernel images, and BusyBox is at the patched 1.37.0-r34

## 1.1.9 (2026-12-17)

* core#2754: Upgraded Julia scripts to Julia 1.13.5 (was 1.9.4) with current packages: IJulia 1.34.5, CSV 1.3.0, DataFrames 1.8.3, JSON 1.13.4, Plots 1.41.11, HTTP 1.11.1, Parquet2 0.2.37, HypothesisTests 0.12.3, MultivariateStats 0.10.5. This removes 16 Critical and 91 High CVEs from Julia's bundled libraries (curl, libssh2, libgit2, mbedTLS, nghttp2, p7zip). `JSON.parse` now returns a `JSON.Object`, which still works like a dictionary
* core#1952: Fixed Julia plots: `display(plot)` returns PNG and SVG output again
* core#2753: Upgraded Node.js scripts to Node 22.24.0 (security release, 4 High CVEs)

## 1.1.8 (2026-12-16)

* Octave scripts run on Octave 10.3 (was 6.4) with current Forge packages: control 4.3.0, signal 1.4.9, statistics 1.8.2, io 2.7.2, optim 1.6.3, and NLopt 2.11.0. The symbolic package (3.2.2) is installed but cannot run: it needs Python and SymPy, which the image does not have (1.1.7 had no SymPy either). The old environment's OpenSSL 1.1.1w, HDF5, GLib, libxml2, GraphicsMagick, Qt and Perl CVEs are gone; Qt, Perl and Python are no longer in the Octave image
* The R image no longer carries Python (it came only with nlopt's Python bindings), which closes CVE-2026-115557

## 1.1.7 (2026-12-16)

* Rebuilt the jkg_* kernel images from master: current Alpine base patches (busybox, OpenSSL). The ffmpeg CVEs in jkg_python (CVE-2026-135736, CVE-2026-135743 and the rest of the 8.1.2 batch) are published as not affected: ffmpeg is only OpenCV's video I/O dependency, and the 9.1 fix cannot be installed next to gcld3 yet

## 1.1.6 (2026-11-23)

* Rebuilt the jkg_* kernel images from master: the Node.js kernel runs on Node 22.23.5 (November 2026 security release), the other images pick up current base and dependency patches

## 1.1.5 (2026-11-18)

* [core#1692](https://github.com/datagrok-ai/core/issues/1692): Fixed Julia scripts failing with "Worker did not start the julia script: no data read within 45 s" on hosts whose CPU differs from the image build machine (jkg_julia 1.1.5 is precompiled for a portable CPU target); the other jkg_* images are rebuilt from master

## 1.1.4 (2026-11-04)

* Rebuilt the jkg_* kernel images with zero vulnerability findings: tornado 6.6 from PyPI in the gateway and Python environments (conda-forge stops at 6.5.10); the Octave kernel runs from the gateway's Python 3.11 instead of the Octave prefix's 3.10; the Node.js kernel moved from Node 18 (end of life) to Node 22, with a small zeromq 6 kernel replacing ijavascript's jmp/zeromq 5 transport (nel still runs the code, so scripts behave the same)

## 1.1.3 (2026-11-03)

* Rebuilt the jkg_* kernel images from master: jkg_octave clears its tornado HIGHs (tornado 6.5.10 from PyPI; conda-forge has no Python 3.10 build past 6.5.8), the other images pick up current base and dependency patches

## 1.1.2 (2026-10-14)

* [core#811](https://github.com/datagrok-ai/core/issues/811): Rebuilt the jkg_* kernel images from master: a script that a kernel does not start within 15 s is resent to a fresh kernel (Octave), instead of the worker reusing a wedged kernel until restarted

## 1.1.1 (2026-09-08)

* GROK-20743: Rebuilt jkg_nodejs — 1.1.0 shipped a js-api bundle without the Node runtime ports, so every Node.js script failed at bootstrap with "NoSuchMethodError: method not found: 'call'"; the other kernel images are the 1.1.0 builds under the new tag

## 1.1.0 (2026-08-12)

* GROK-18695: Rebuilt the jkg_* kernel images with remediated vulnerabilities — 357 findings (16 critical / 153 high) across the six images reduced to 5, none critical
* GROK-18695: Upgraded the Python science environment to Python 3.11 — mlflow 3.15, pyarrow 24, pytorch ≥2.6, transformers 5, pillow 12, pandas 2.3, numpy 1.26 (tensorflow 2.15 pip wheel keeps the Keras 2 API)
* GROK-18695: Replaced pycld3 (no builds past Python 3.8) with a cld3-compatible shim over conda-forge gcld3, keeping `import cld3` working
* GROK-18695: Removed unused packages from the Python environment (kyotocabinet, python-flair, jupyter/gunicorn/Flask leftovers, the django-pulling `image` package)
* GROK-18695: Modernized the Octave environment toolchain (python 3.10, current pip/setuptools) and dropped CPython's bundled ensurepip wheels from all conda environments
