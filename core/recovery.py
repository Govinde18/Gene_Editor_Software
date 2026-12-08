"""Atomic local recovery copies, separated by locked application sessions."""
from dataclasses import dataclass
from datetime import datetime,timezone
from pathlib import Path
import hashlib
import json
import re
import uuid
from PySide6.QtCore import QLockFile
from core.protein import _atomic_text,ProteinRecord
from core.sequence import Sequence,normalize_dna

MAX_BYTES=30_000_000
IDENTIFIER=re.compile(r"[0-9a-f]{32}\Z")


@dataclass
class RecoveryEntry:
    path:Path
    name:str
    kind:str
    timestamp:str
    source:str
    error:str=""


def decode_recovery(data):
    if not isinstance(data,dict) or data.get("format")!="govinde-recovery" or data.get("version")!=1:
        raise ValueError("Unsupported recovery format.")
    payload=data.get("payload")
    if not isinstance(payload,dict):raise ValueError("Missing recovery data.")
    if data.get("kind")=="dna":
        result=Sequence.from_dict(payload)
        if any(not isinstance(getattr(result,key),str) for key in ("name","seq","topology","description","comments","source")):
            raise ValueError("Invalid DNA recovery metadata.")
        if result.topology not in ("linear","circular"):raise ValueError("Invalid DNA recovery topology.")
        result.seq=normalize_dna(result.seq)
        return result
    if data.get("kind")=="protein":return ProteinRecord(**payload)
    if data.get('kind')=='rna':
        from core.rna import RNARecord
        return RNARecord.from_dict(payload)
    if data.get('kind')=='alignment':
        from core.alignment_io import validate_alignment
        return validate_alignment(payload)
    if data.get('kind')=='trace':
        from core.chromatogram import Chromatogram
        return Chromatogram(**payload)
    raise ValueError("Unknown recovery document type.")


class RecoveryStore:
    def __init__(self,root):
        self.root=Path(root).resolve();self.root.mkdir(parents=True,exist_ok=True)
        self.session=uuid.uuid4().hex;self.folder=self.root/self.session
        self.lock=QLockFile(str(self.root/(self.session+".lock")))
        self.lock.setStaleLockTime(0)
        if not self.lock.tryLock(0):raise OSError("Cannot create a recovery session lock.")
        self.folder.mkdir();self._hashes={};self._review_locks={};self.scan_warning=""

    def write(self,identifier,kind,payload,source="",history=None,construct_history=None):
        if not IDENTIFIER.fullmatch(identifier):raise ValueError("Invalid recovery identifier.")
        if kind not in ("dna","protein","rna","alignment","trace"):raise ValueError("Invalid recovery kind.")
        content={"format":"govinde-recovery","version":1,"kind":kind,"payload":payload,
                 "source":str(source or ""),"history":history or [],"construct_history":construct_history or {}}
        encoded=json.dumps(content,ensure_ascii=False,sort_keys=True)
        if len(encoded.encode("utf-8"))>MAX_BYTES:raise ValueError("Recovery copy exceeds the 30 MB document limit.")
        digest=hashlib.sha256(encoded.encode("utf-8")).hexdigest()
        target=self.folder/(identifier+".json")
        if self._hashes.get(identifier)==digest and target.exists():return target
        content["timestamp"]=datetime.now(timezone.utc).isoformat(timespec="seconds")
        _atomic_text(target,json.dumps(content,ensure_ascii=False))
        self._hashes[identifier]=digest
        return target

    def remove(self,identifier):
        if not IDENTIFIER.fullmatch(identifier):raise ValueError("Invalid recovery identifier.")
        (self.folder/(identifier+".json")).unlink(missing_ok=True)
        self._hashes.pop(identifier,None)

    def discover(self):
        self.release_review();self.scan_warning="";entries=[];total=0
        for folder in sorted(self.root.iterdir()):
            if not IDENTIFIER.fullmatch(folder.name) or not folder.is_dir() or folder.is_symlink() or folder==self.folder:continue
            lock=QLockFile(str(self.root/(folder.name+".lock")));lock.setStaleLockTime(0)
            if not lock.tryLock(0):continue  # Another live instance still owns this session.
            self._review_locks[folder.name]=lock
            for path in sorted(folder.glob("*.json")):
                if not IDENTIFIER.fullmatch(path.stem) or path.is_symlink():continue
                if len(entries)>=200 or total>100_000_000:
                    self.scan_warning="Only the first 200 copies / 100 MB were scanned. Remaining copies are kept on disk."
                    return entries
                try:
                    size=path.stat().st_size;total+=size
                    if size>MAX_BYTES:raise ValueError("Recovery file is too large.")
                    data=json.loads(path.read_text(encoding="utf-8"))
                    record=decode_recovery(data)
                    name=record.get('name','Alignment') if data['kind']=='alignment' else record.name
                    entries.append(RecoveryEntry(path,name,data["kind"],str(data.get("timestamp","")),str(data.get("source",""))))
                except (OSError,ValueError,TypeError,KeyError,AttributeError,IndexError) as error:
                    entries.append(RecoveryEntry(path,path.stem,"unknown","","",str(error)))
        return sorted(entries,key=lambda entry:entry.timestamp,reverse=True)

    def read(self,entry):
        self._check_entry(entry)
        if entry.path.stat().st_size>MAX_BYTES:raise ValueError("Recovery file is too large.")
        data=json.loads(entry.path.read_text(encoding="utf-8"))
        return decode_recovery(data),data

    def _check_entry(self,entry):
        path=entry.path
        if (path.parent.parent!=self.root or path.parent.name not in self._review_locks or
                not IDENTIFIER.fullmatch(path.stem) or path.suffix!=".json" or path.is_symlink()):
            raise ValueError("Recovery copy is outside the locked session.")

    def remove_entry(self,entry):
        self._check_entry(entry);entry.path.unlink(missing_ok=True)
        try:entry.path.parent.rmdir()
        except OSError:pass

    def release_review(self):
        for lock in self._review_locks.values():lock.unlock()
        self._review_locks.clear()

    def close(self,clean=False):
        self.release_review()
        try:
            if clean:
                for path in self.folder.glob("*.json"):
                    if IDENTIFIER.fullmatch(path.stem) and not path.is_symlink():path.unlink(missing_ok=True)
                try:self.folder.rmdir()
                except OSError:pass
        finally:self.lock.unlock()
