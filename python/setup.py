import glob
import os
from setuptools import setup, Extension
import pybind11
from pybind11.setup_helpers import ParallelCompile, Pybind11Extension, build_ext

HERE = os.path.dirname(os.path.abspath(__file__))
# headers: ../include in the repository, ./include in a source distribution
INC = os.path.join(HERE, "include") if os.path.isdir(os.path.join(HERE, "include", "perseus")) else os.path.join(HERE, "..", "include")

# one file per family of engines (see src/common.hpp); relative paths, as setuptools wants them
os.chdir(HERE)
SOURCES = sorted(glob.glob(os.path.join("src", "*.cpp")))
DEPENDS = glob.glob(os.path.join("src", "*.hpp")) + glob.glob(os.path.join(INC, "perseus", "*.hpp"))


def jobs():
    """Files compiled at the same time: the biggest takes 2.6 GB, so one per 3 GB of memory. $PERSEUS_BUILD_JOBS overrides."""
    try:
        memory = os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")
    except (AttributeError, ValueError, OSError):
        memory = 6e9
    return max(1, min(os.cpu_count() or 1, int(memory // 3e9)))


ParallelCompile("PERSEUS_BUILD_JOBS", default=jobs()).install()

if os.name == "nt":
    # Windows needs MinGW-w64 (g++ on the PATH): Microsoft's compiler has no 128-bit integers. pybind11's helper only
    # knows Microsoft's flags, so this is a plain Extension. The GCC runtime is linked statically: the module depends
    # on nothing but Python and Windows' own C library.
    ext = Extension(
        "perseus._perseus",
        SOURCES,
        depends=DEPENDS,
        include_dirs=[INC, pybind11.get_include()],
        define_macros=[("MS_WIN64", None)],
        language="c++",
        extra_compile_args=["-std=c++17", "-O3", "-g0", "-pthread", "-fvisibility=hidden", "-Wa,-mbig-obj"],
        extra_link_args=["-static", "-pthread", "-s"],
    )
    setup(packages=["perseus"], ext_modules=[ext], options={"build_ext": {"compiler": "mingw32"}})
else:
    ext = Pybind11Extension(
        "perseus._perseus",
        SOURCES,
        depends=DEPENDS,
        include_dirs=[INC],
        cxx_std=17,
        extra_compile_args=["-O3"],
    )
    setup(packages=["perseus"], ext_modules=[ext], cmdclass={"build_ext": build_ext})
