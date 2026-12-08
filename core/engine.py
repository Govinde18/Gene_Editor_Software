"""Core Engine: central hub that connects all subsystems.

Events
------
sequence_loaded (seq)          heavy: a file was opened / a new sequence set
sequence_edited (seq, cmd)     light: bases inserted / deleted / undone
features_changed (features)    feature list modified
primers_changed (primers)      primer list modified
history_changed ()             undo stack / history modified
sequence_saved (path)
dirty_changed (bool)
"""

from __future__ import annotations
import os
import tempfile
from typing import Optional, Callable

from .sequence import Sequence, normalize_dna
from .features import Feature
from .commands import Command, HistoryEntry, DocumentCommand
from .primers import Primer, load_primers, save_primers


class CoreEngine:
    """One engine per open document (file tab)."""

    def __init__(self):
        self.sequence: Optional[Sequence] = None
        self.file_path: Optional[str] = None
        self._listeners: dict[str, list[Callable]] = {}
        self._undo: list[Command] = []
        self._redo: list[Command] = []
        self.history: list[HistoryEntry] = []
        self._dirty = False
        self._merge_barrier = True
        self.experiment_history={"nodes":[],"active":None}

    # ------------------------------------------------------------------ #
    # Event bus (lightweight signal/slot without Qt dependency)
    # ------------------------------------------------------------------ #
    def subscribe(self, event: str, callback: Callable):
        self._listeners.setdefault(event, []).append(callback)

    def unsubscribe(self, event: str, callback: Callable):
        lst = self._listeners.get(event, [])
        if callback in lst:
            lst.remove(callback)

    def emit(self, event: str, *args, **kwargs):
        for cb in list(self._listeners.get(event, [])):
            try:
                cb(*args, **kwargs)
            except Exception as exc:
                import traceback
                print(f"[CoreEngine] listener error ({event}): {exc}")
                traceback.print_exc()

    # ------------------------------------------------------------------ #
    # Dirty flag
    # ------------------------------------------------------------------ #
    @property
    def dirty(self) -> bool:
        return self._dirty

    def _set_dirty(self, value: bool):
        if value != self._dirty:
            self._dirty = value
            self.emit("dirty_changed", value)

    # ------------------------------------------------------------------ #
    # File I/O
    # ------------------------------------------------------------------ #
    @staticmethod
    def parse_file(filepath: str) -> Sequence:
        ext = os.path.splitext(filepath)[1].lower()
        if ext == ".gge":
            from .file_io.project import read_project
            seq, _ = read_project(filepath)
        elif ext == ".dna":
            from .file_io.snapgene_parser import parse_snapgene
            seq = parse_snapgene(filepath)
        elif ext in (".gb", ".gbk", ".genbank", ".gbff"):
            from .file_io.genbank_parser import parse_genbank
            seq = parse_genbank(filepath)
        elif ext in ('.embl','.fastq','.fq'):
            from Bio import SeqIO
            from core.file_io.genbank_parser import sequence_from_record
            if os.path.getsize(filepath)>20_000_000:raise ValueError('Sequence input exceeds 20 MB')
            record=SeqIO.read(filepath,'embl' if ext=='.embl' else 'fastq')
            if 'U' in str(record.seq).upper():raise ValueError('Open RNA in the dedicated RNA workspace to preserve U bases')
            seq=sequence_from_record(record)
            if record.letter_annotations.get('phred_quality') is not None:
                from core.workspace_state import reference_hash
                seq.file_metadata['source_quality']=dict(sequence_sha256=reference_hash(seq.seq),phred_quality=record.letter_annotations['phred_quality'])
        elif ext in (".fasta", ".fa", ".fna", ".ffn", ".faa", ".frn", ".txt", ".seq"):
            from .file_io.fasta_parser import parse_fasta
            seq = parse_fasta(filepath)
        else:
            raise ValueError(f"Unsupported file format: {ext}")
        if not seq.name or (seq.name == "Untitled" and ext!=".gge"):
            seq.name = os.path.splitext(os.path.basename(filepath))[0]
        return seq

    def load_file(self, filepath: str) -> Sequence:
        from .cloning_annotations import load_cloning_source
        seq = load_cloning_source(filepath,parser=self.parse_file)
        self.file_path = filepath
        for p in seq.primers:
            if seq.hybridization.get("enabled",False):
                from .hybridization import relocate_primer
                relocate_primer(seq,p)
            elif not p.is_bound:
                p.locate(seq.seq, seq.is_circular)
            if not p.tm:
                p.compute_tm()

        self._install(seq, f"Opened {os.path.basename(filepath)}")
        if filepath.lower().endswith(".gge"):
            from .file_io.project import read_project
            _, history = read_project(filepath)
            self.history = [HistoryEntry(kind=h["kind"], description=h["description"],
                             position=h["position"], timestamp=h["timestamp"],
                             undone=h.get("undone", False)) for h in history] + self.history
            self.emit("history_changed")
        return seq

    def new_sequence(self, name: str = "Untitled", seq: str = "",
                     topology: str = "circular") -> Sequence:
        s = Sequence(name=name, seq=normalize_dna(seq), topology=topology)
        self.file_path = None
        self._install(s, "New sequence")
        self._set_dirty(True)
        return s

    def set_sequence(self, seq: Sequence, file_path: Optional[str] = None,
                     description: str = "Sequence set"):
        self.file_path = file_path
        self._install(seq, description)

    def _install(self, seq: Sequence, description: str):
        self.sequence = seq
        from copy import deepcopy
        self.experiment_history=deepcopy(getattr(seq,'_saved_provenance',{"nodes":[],"active":None}))
        self._undo.clear()
        self._redo.clear()
        self.history = [HistoryEntry(kind="load", description=description, position=0)]
        self._dirty = False
        self.emit("sequence_loaded", seq)
        self.emit("history_changed")
        self.emit("dirty_changed", False)

    # ------------------------------------------------------------------ #
    def save(self, filepath: Optional[str] = None) -> str:
        """Save in the format implied by the extension (default: original path)."""
        if self.sequence is None:
            raise RuntimeError("No sequence loaded")
        path = filepath or self.file_path
        if not path:
            raise RuntimeError("No file path")
        ext = os.path.splitext(path)[1].lower()
        if ext not in (".gge", ".dna", ".gb", ".gbk", ".genbank", ".gbff", ".fasta", ".fa", ".fna", ".seq", ".txt",'.embl','.fastq','.fq'):
            raise ValueError(f"Unsupported save format: {ext}")
        path = os.path.abspath(path)
        self.emit('before_save')
        fd, temporary = tempfile.mkstemp(prefix=".gge-save-", suffix=ext, dir=os.path.dirname(path))
        os.close(fd)
        try:
            if ext == ".gge":
                from .file_io.project import write_project
                write_project(self.sequence, temporary, self.history,self.experiment_history)
            elif ext == ".dna":
                from .file_io.snapgene_writer import write_snapgene
                write_snapgene(self.sequence, temporary)
            elif ext in (".gb", ".gbk", ".genbank", ".gbff"):
                from .file_io.genbank_writer import write_genbank
                write_genbank(self.sequence, temporary)
            elif ext in ('.embl','.fastq','.fq'):
                from core.file_io.genbank_writer import write_additional
                write_additional(self.sequence,temporary,'embl' if ext=='.embl' else 'fastq')
            else:
                self._write_fasta(temporary)
            os.replace(temporary, path)
        finally:
            if os.path.exists(temporary):
                os.unlink(temporary)
        self.file_path = path
        self.save_primers()
        self._merge_barrier = True
        self._set_dirty(False)
        self.emit("sequence_saved", path)
        return path

    def save_genbank(self, filepath: str):
        if self.sequence is None:
            raise RuntimeError("No sequence loaded")
        from .file_io.genbank_writer import write_genbank
        self._atomic_export(filepath,lambda temporary:write_genbank(self.sequence,temporary))
        self.emit("sequence_saved", filepath)

    def save_fasta(self, filepath: str):
        if self.sequence is None:
            raise RuntimeError("No sequence loaded")
        self._atomic_export(filepath,self._write_fasta)
        self.emit("sequence_saved", filepath)

    def save_dna(self, filepath: str):
        if self.sequence is None:
            raise RuntimeError("No sequence loaded")
        from .file_io.snapgene_writer import write_snapgene
        self._atomic_export(filepath,lambda temporary:write_snapgene(self.sequence,temporary))
        self.emit("sequence_saved", filepath)

    def export_additional(self,filepath,fmt):
        if self.sequence is None:raise ValueError('Open DNA first')
        from .file_io.genbank_writer import write_additional
        fd,temp=tempfile.mkstemp(prefix='.sequence-export-',suffix='.'+fmt,dir=os.path.dirname(os.path.abspath(filepath)));os.close(fd)
        try:
            write_additional(self.sequence,temp,fmt);os.replace(temp,filepath)
        finally:
            if os.path.exists(temp):os.unlink(temp)

    @staticmethod
    def _atomic_export(filepath,writer):
        path=os.path.abspath(filepath);fd,temporary=tempfile.mkstemp(prefix='.gge-export-',suffix=os.path.splitext(path)[1],dir=os.path.dirname(path));os.close(fd)
        try:writer(temporary);os.replace(temporary,path)
        finally:
            if os.path.exists(temporary):os.unlink(temporary)

    def _write_fasta(self, filepath: str):
        with open(filepath, "w",encoding='utf-8') as fh:
            header=' '.join(self.sequence.name.split()) or 'Untitled'
            fh.write(f">{header}\n")
            seq = self.sequence.seq
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")

    def save_primers(self):
        if self.sequence and self.file_path:
            save_primers(self.file_path, self.sequence.primers)

    # ------------------------------------------------------------------ #
    # Undo / redo
    # ------------------------------------------------------------------ #
    def do(self, cmd: Command):
        if self.sequence is None:
            return
        before=self.sequence.clone() if not self.experiment_history.get('nodes') else None
        cmd.apply(self.sequence)
        from core.experiment_history import append_step
        if before is not None:append_step(self.experiment_history,before,'Starting construct','source')
        self._redo.clear()
        merged=False
        if self._undo and not self._merge_barrier and self._undo[-1].try_merge(cmd):
            merged=True
            last = self._undo[-1]
            for h in self.history:
                if h.command is last:
                    h.description = last.describe()
                    h.position = last.position
                    h.timestamp = last.timestamp
        else:
            self._undo.append(cmd)
            self.history.append(HistoryEntry(kind=cmd.kind, description=cmd.describe(),
                                             position=cmd.position, timestamp=cmd.timestamp,
                                             command=cmd))
        if merged and self.experiment_history.get('nodes') and not self.experiment_history.get('limit_warning'):
            from core.experiment_history import pack_snapshot
            node=self.experiment_history['nodes'][-1];node['label']=self._undo[-1].describe();node['length']=len(self.sequence)
            try:node['snapshot']=pack_snapshot(self.sequence)
            except ValueError:node['snapshot']=None
        else:append_step(self.experiment_history,self.sequence,cmd.describe(),cmd.kind)
        self._merge_barrier = False
        self._set_dirty(True)
        self.emit("sequence_edited", self.sequence, cmd)
        self.emit("history_changed")

    def undo(self) -> Optional[Command]:
        if not self._undo or self.sequence is None:
            return None
        self._merge_barrier = True
        cmd = self._undo.pop()
        cmd.revert(self.sequence)
        from core.experiment_history import append_step
        append_step(self.experiment_history,self.sequence,'Undo: '+cmd.describe(),'undo')
        self._redo.append(cmd)
        for h in self.history:
            if h.command is cmd:
                h.undone = True
        self._set_dirty(True)
        self.emit("sequence_edited", self.sequence, cmd)
        self.emit("history_changed")
        return cmd

    def redo(self) -> Optional[Command]:
        if not self._redo or self.sequence is None:
            return None
        self._merge_barrier = True
        cmd = self._redo.pop()
        cmd.apply(self.sequence)
        from core.experiment_history import append_step
        append_step(self.experiment_history,self.sequence,'Redo: '+cmd.describe(),'redo')
        self._undo.append(cmd)
        for h in self.history:
            if h.command is cmd:
                h.undone = False
        self._set_dirty(True)
        self.emit("sequence_edited", self.sequence, cmd)
        self.emit("history_changed")
        return cmd

    def checkpoint_construct(self,label='Named checkpoint'):
        if self.sequence is None:return None
        from core.experiment_history import append_step
        node=append_step(self.experiment_history,self.sequence,label,'checkpoint')
        self._merge_barrier=True
        self._set_dirty(True);self.emit('history_changed');return node

    def undo_to(self, entry: HistoryEntry):
        """Undo every command up to and including *entry*."""
        if entry.command is None or entry.command not in self._undo:
            return
        while self._undo and self._undo[-1] is not entry.command:
            self.undo()
        self.undo()

    @property
    def can_undo(self) -> bool:
        return bool(self._undo)

    @property
    def can_redo(self) -> bool:
        return bool(self._redo)

    # ------------------------------------------------------------------ #
    # Features
    # ------------------------------------------------------------------ #
    def _change(self, kind, description, mutate, position=0):
        if self.sequence is not None:
            self.do(DocumentCommand(kind, description, mutate, position))
            if kind == "feature":
                self.emit("features_changed", self.sequence.features)
            if kind == "primer":
                self.emit("primers_changed", self.sequence.primers)

    def add_feature(self, feature: Feature):
        self._change("feature", f"Added feature '{feature.label}'",
                     lambda seq: seq.features.append(feature.copy()), feature.start)

    def add_features(self, features):
        """Install reviewed annotations as a single undoable document operation."""
        from .feature_library import feature_key
        seen={feature_key(f) for f in self.sequence.features} if self.sequence else set()
        additions=[]
        for feature in features:
            key=feature_key(feature)
            if key not in seen:additions.append(feature.copy());seen.add(key)
        if additions:
            self._change("feature",f"Added {len(additions)} detected features",
                         lambda seq:seq.features.extend(f.copy() for f in additions))
        return len(additions)

    def remove_feature(self, feature: Feature):
        idx=next((i for i,f in enumerate(self.sequence.features) if f is feature),None) if self.sequence is not None else None
        if idx is not None:
            self._change("feature", f"Deleted feature '{feature.label}'",
                         lambda seq: seq.features.pop(idx), feature.start)

    def remove_features(self, features):
        """Delete exact current records together, preserving one Undo step."""
        if self.sequence is None:return 0
        requested={id(feature) for feature in features}
        indices=[i for i,feature in enumerate(self.sequence.features) if id(feature) in requested]
        if not indices:return 0
        def mutate(sequence):
            for index in reversed(indices):sequence.features.pop(index)
        self._change('feature',f'Deleted {len(indices)} feature(s)',mutate,self.sequence.features[indices[0]].start)
        return len(indices)

    def update_feature(self, old: Feature, new: Feature):
        idx=next((i for i,f in enumerate(self.sequence.features) if f is old),None) if self.sequence is not None else None
        if idx is not None:
            self._change("feature", f"Edited feature '{new.label}'",
                         lambda seq: seq.features.__setitem__(idx, new.copy()), new.start)
            return self.sequence.features[idx]
        return None

    def set_feature_visibility(self, features, visible):
        """Show or hide exact current records as one undoable annotation edit."""
        if self.sequence is None:return 0
        requested={id(f) for f in features};visible=bool(visible)
        indices=[i for i,f in enumerate(self.sequence.features) if id(f) in requested and f.visible!=visible]
        if not indices:return 0
        def mutate(sequence):
            for index in indices:sequence.features[index].visible=visible
        self._change('feature',f"{'Showed' if visible else 'Hid'} {len(indices)} feature(s)",mutate)
        return len(indices)

    # ------------------------------------------------------------------ #
    # Primers
    # ------------------------------------------------------------------ #
    def add_primers(self,primers,locate=True):
        """Add a prepared collection as one undoable edit without changing inputs."""
        from .primer_batches import add_primers
        return add_primers(self,primers,locate)

    def add_primer(self, primer: Primer, locate: bool = True):
        if self.sequence is None:
            return
        if locate and not primer.is_bound:
            if self.sequence.hybridization.get("enabled",False):
                from .hybridization import relocate_primer
                relocate_primer(self.sequence,primer)
            else:primer.locate(self.sequence.seq, self.sequence.is_circular)
        if not primer.tm:
            primer.compute_tm()
        from copy import deepcopy
        self._change("primer", f"Added primer '{primer.name}'",
                     lambda seq: seq.primers.append(deepcopy(primer)), max(0, primer.start))

    def remove_primer(self, primer: Primer):
        idx=next((i for i,p in enumerate(self.sequence.primers) if p is primer),None) if self.sequence is not None else None
        if idx is not None:
            self._change("primer", f"Deleted primer '{primer.name}'",
                         lambda seq: seq.primers.pop(idx), max(0, primer.start))

    def update_primer(self, old: Primer, new: Primer):
        """Replace a primer as one undoable document edit."""
        idx=next((i for i,p in enumerate(self.sequence.primers) if p is old),None) if self.sequence is not None else None
        if idx is not None:
            from copy import deepcopy
            self._change("primer",f"Edited primer '{new.name}'",
                         lambda seq:seq.primers.__setitem__(idx,deepcopy(new)),max(0,new.start))

    def set_primer_visibility(self, primers, visible):
        """Show or hide existing records by identity as one undoable edit."""
        if self.sequence is None:return 0
        requested={id(p) for p in primers};visible=bool(visible)
        indices=[i for i,p in enumerate(self.sequence.primers) if id(p) in requested and p.visible!=visible]
        if not indices:return 0
        def mutate(sequence):
            for index in indices:sequence.primers[index].visible=visible
        self._change('primer',f"{'Showed' if visible else 'Hid'} {len(indices)} primer(s)",mutate)
        return len(indices)

    def set_primer_color(self, primers, color):
        """Set/reset exact current primer colors together as one Undo step."""
        import re
        if color is not None:
            if not isinstance(color,str) or not re.fullmatch(r'#[0-9a-fA-F]{6}',color):
                raise ValueError('Choose an RGB color such as #336699, or reset to the strand default')
            color=color.lower()
        if self.sequence is None:return 0
        requested={id(primer) for primer in primers}
        indices=[i for i,primer in enumerate(self.sequence.primers) if id(primer) in requested and not (primer.color==color or isinstance(primer.color,str) and color is not None and primer.color.lower()==color)]
        if not indices:return 0
        def mutate(sequence):
            for index in indices:sequence.primers[index].color=color
        self._change('primer',f"{'Reset' if color is None else 'Changed'} color for {len(indices)} primer(s)",mutate)
        return len(indices)

    def primers_modified(self):
        if self.sequence:
            self._set_dirty(True)
            self.emit("primers_changed", self.sequence.primers)

    def orient_sequence(self,operation,origin=0):
        from .sequence_orientation import orient_sequence
        if self.sequence is None:raise ValueError("Open a DNA document first.")
        result=orient_sequence(self.sequence,operation,origin)
        if result.to_dict()==self.sequence.to_dict():return False
        description=("Reverse-complemented entire DNA document" if operation=="reverse_complement" else
                     f"Changed circular sequence start to previous base {origin+1}")
        self.do(DocumentCommand("orientation",description,lambda sequence:DocumentCommand._restore(sequence,result)))
        return True

    # ------------------------------------------------------------------ #
    def _log(self, kind: str, description: str, position: int):
        self.history.append(HistoryEntry(kind=kind, description=description, position=position))
        self.emit("history_changed")

    def set_topology(self, topology: str):
        if topology not in ("linear", "circular"):
            raise ValueError("Topology must be linear or circular")
        if self.sequence is not None and self.sequence.topology != topology:
            self._change("topology", f"Topology set to {topology}",
                         lambda seq: setattr(seq, "topology", topology))

    def update_metadata(self, name, description, comments, source):
        def mutate(seq):
            seq.name, seq.description, seq.comments, seq.source = name, description, comments, source
        self._change("notes", "Updated document notes", mutate)

    # ------------------------------------------------------------------ #
    # Convenience accessors
    # ------------------------------------------------------------------ #
    @property
    def seq_str(self) -> str:
        return self.sequence.seq if self.sequence else ""

    @property
    def seq_len(self) -> int:
        return len(self.sequence) if self.sequence else 0

    @property
    def display_name(self) -> str:
        if self.sequence:
            return self.sequence.name or "Untitled"
        return "Untitled"
