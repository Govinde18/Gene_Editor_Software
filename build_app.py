"""Build the Windows app without changing the system Python installation."""
import sys
import dis
import os
from pathlib import Path

# CPython 3.10.0 bpo-45757: dis fails to reset EXTENDED_ARG before a no-arg
# opcode. Apply the upstream behavior in this build process only.
# https://bugs.python.org/issue45757
if sys.version_info[:3] == (3, 10, 0):
    def unpack_opargs(code):
        extended_arg = 0
        for index in range(0, len(code), 2):
            opcode = code[index]
            if opcode >= dis.HAVE_ARGUMENT:
                argument = code[index + 1] | extended_arg
                extended_arg = (argument << 8) if opcode == dis.EXTENDED_ARG else 0
            else:
                argument = None
                extended_arg = 0
            yield index, opcode, argument
    dis._unpack_opargs = unpack_opargs

def activation_requested(environment=None):
    """Building a candidate must not replace the last validated application."""
    environment=os.environ if environment is None else environment
    return environment.get('GOVINDE_ACTIVATE_BUILD','0')=='1'


if __name__ == "__main__":
    from PyInstaller.__main__ import run
    from Bio.Align import substitution_matrices
    from core.release import VERSION,WINDOWS_VERSION
    from PyInstaller.utils.win32.versioninfo import VSVersionInfo,FixedFileInfo,StringFileInfo,StringTable,StringStruct,VarFileInfo,VarStruct
    root = Path(__file__).resolve().parent
    public=os.environ.get('GOVINDE_PUBLIC_BUILD','1')=='1'
    import json
    profile=root/'build/release-profile.json';profile.parent.mkdir(exist_ok=True)
    profile.write_text(json.dumps(dict(profile='public-gpl' if public else 'local-full',version=VERSION)),encoding='utf-8')
    rna_args=['--exclude-module','RNA','--exclude-module','_RNA'] if public else ['--collect-all','RNA']
    distpath=Path(os.environ.get("GOVINDE_BUILD_DISTPATH",str(root / "dist/sidebar")))
    version_file=root/"build/windows-version.txt";version_file.parent.mkdir(exist_ok=True)
    info=VSVersionInfo(ffi=FixedFileInfo(filevers=WINDOWS_VERSION,prodvers=WINDOWS_VERSION,mask=0x3f,
        flags=0x2,OS=0x40004,fileType=0x1,subtype=0,date=(0,0)),kids=[
        StringFileInfo([StringTable("040904B0",[StringStruct(key,value) for key,value in {
            "FileDescription":"Govinde Gene Editor (Preview)","FileVersion":".".join(map(str,WINDOWS_VERSION)),
            "ProductName":"Govinde Gene Editor","ProductVersion":VERSION,"OriginalFilename":"GovindeGeneEditor.exe"}.items()])]),
        VarFileInfo([VarStruct("Translation",[1033,1200])])])
    version_file.write_text(str(info),encoding="utf-8")
    # ViennaRNA needs a current C++ standard library. Qt wheels can bundle an
    # older build; distribute one consistent app-local runtime, never alter Windows.
    runtime=Path(os.environ.get('WINDIR','C:/Windows'))/'System32'
    cpp_names=('msvcp140.dll','vcruntime140.dll','vcruntime140_1.dll')
    cpp_args=[]
    for name in cpp_names:
        if not (runtime/name).is_file():raise RuntimeError('Install the current Microsoft Visual C++ x64 Redistributable before building')
        cpp_args.extend(['--add-binary',str(runtime/name)+';.'])
    workpath=root/'build'/('work-'+distpath.name)
    run(["--clean", "--workpath",str(workpath),"--noconfirm", "--windowed", "--distpath", str(distpath), "--name", "GovindeGeneEditor",
         *cpp_args,
         "--paths",str(root / "third_party/python"),
         "--collect-all", "rapidfuzz",
         "--exclude-module", "rapidfuzz.__pyinstaller",
         "--collect-all", "primer3",
         *rna_args,
         "--add-data",str(profile)+';.',
         "--add-data",str(root/'LICENSE')+';.',
         "--add-data",str(root/'COPYRIGHT_NOTICE.txt')+';.',
         "--icon", str(root / "assets/icon.ico"),
         "--version-file",str(version_file),
         "--add-data", str(root / "assets") + ";assets",
         "--add-data", str(root / "examples") + ";examples",
         "--add-data", str(root / "third_party/muscle") + ";third_party/muscle",
         "--add-data", str(root / "third_party/mafft") + ";third_party/mafft",
         "--add-data", str(root / "third_party/crispr") + ";third_party/crispr",
         "--add-data", str(root / "third_party/common_features") + ";third_party/common_features",
         "--add-data", str(root / "third_party/manifest.json") + ";third_party",
         "--add-data", str(root / "docs/CLONING_GUIDE.md") + ";docs",
         "--add-data", str(root / "docs/GIBSON_WORKFLOW_AUDIT.md") + ";docs",
         "--add-data", str(root / "docs/GOLDEN_GATE_WORKFLOW_AUDIT.md") + ";docs",
         "--add-data", str(root / "docs/HOMOLOGY_WORKFLOW_AUDIT.md") + ";docs",
         "--add-data", str(root / "docs/SINGLE_STRAND_WORKFLOW_AUDIT.md") + ";docs",
         "--add-data", str(root / "docs/MOLECULAR_GUIDE.md") + ";docs",
         "--add-data", str(root / "docs/WORKSPACE_GUIDE.md") + ";docs",
         "--add-data", str(root / "docs/GEL_SIMULATION.md") + ";docs",
         "--add-data", str(root / "docs/EXPANSION_GUIDE.md") + ";docs",
         "--add-data", str(root / "docs/KEYBOARD_SHORTCUTS.md") + ";docs",
         "--add-data", str(root / "docs/PRESENTATION_GUIDE.md") + ";docs",
         "--add-data", str(root / "docs/NAVIGATION_AND_DISPLAY.md") + ";docs",
         "--add-data", str(root / "docs/DISTRIBUTION.md") + ";docs",
         "--add-data", str(root / "docs/TESTER_CHECKLIST.md") + ";docs",
         "--add-data", str(root / "docs/COMMON_FEATURES.md") + ";docs",
         "--add-data", str(root / "tests/fixtures") + ";reference",
         "--add-data", str(Path(substitution_matrices.__file__).parent / "data/BLOSUM62") + ";Bio/Align/substitution_matrices/data",
         str(root / "main.py")])
    # Publish the launcher target only after PyInstaller has completed successfully.
    executable=distpath.resolve()/"GovindeGeneEditor/GovindeGeneEditor.exe"
    if executable.is_file():
        import shutil
        internal=executable.parent/'_internal'
        for name in cpp_names:
            for destination in internal.rglob(name):shutil.copy2(runtime/name,destination)
        from checks.dependency_notices import collect_notices
        if public:collect_notices(internal/'third_party/notices',exclude=('ViennaRNA',))
        else:
            collect_notices(root/'third_party/notices')
            shutil.copytree(root/'third_party/notices',internal/'third_party/notices',dirs_exist_ok=True)
        shutil.copyfile(root/'docs/TESTER_CHECKLIST.md',executable.parent/'START HERE.txt')
    if executable.is_file() and activation_requested():
        import tempfile
        manifest=root/"dist/latest-build.txt";manifest.parent.mkdir(parents=True,exist_ok=True)
        try:target=str(executable.relative_to(root))
        except ValueError:target=str(executable)
        descriptor,temporary=tempfile.mkstemp(prefix=".latest-build-",dir=manifest.parent)
        try:
            with os.fdopen(descriptor,"w",encoding="utf-8") as stream:stream.write(target+"\n")
            os.replace(temporary,manifest)
        finally:
            if os.path.exists(temporary):os.unlink(temporary)
