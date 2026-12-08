"""Undoable edit commands.

Every sequence modification goes through a Command so that the CoreEngine
can maintain an undo / redo stack and an edit history.

    core.do(InsertCommand(pos, "ATGC"))
    core.undo()
    core.redo()
"""

from __future__ import annotations
import time
from dataclasses import dataclass, field
from typing import Optional

from .sequence import Sequence, clean_sequence, normalize_dna
from .display_annotations import copy_display_metadata


MERGE_WINDOW = 2.0   # seconds: consecutive keystrokes closer than this share one undo step


class Command:
    kind: str = "edit"
    position: int = 0
    timestamp: float = 0.0

    def __init__(self):
        self.timestamp = time.time()

    def apply(self, seq: Sequence):          # pragma: no cover - abstract
        raise NotImplementedError

    def revert(self, seq: Sequence):         # pragma: no cover - abstract
        raise NotImplementedError

    def describe(self) -> str:
        return self.kind

    @property
    def cursor_after(self) -> int:
        return self.position

    def try_merge(self, other: "Command") -> bool:
        """Absorb *other* (already applied to the sequence) into this command.

        Used to coalesce consecutive keystrokes into a single undo step.
        Returns True if merged.
        """
        return False


class InsertCommand(Command):
    kind = "insert"

    def __init__(self, pos: int, bases: str):
        super().__init__()
        self.position = pos
        self.bases = normalize_dna(bases)
        self._snapshot: Optional[Sequence] = None

    def apply(self, seq: Sequence):
        self._snapshot = seq.clone()
        seq.insert_bases(self.position, self.bases)

    def revert(self, seq: Sequence):
        self._restore(seq)

    def _restore(self, seq: Sequence):
        if self._snapshot is None:
            return
        seq.seq = self._snapshot.seq
        seq.features = [f.copy() for f in self._snapshot.features]
        seq.primers = [type(p).from_dict(p.to_dict()) for p in self._snapshot.primers]
        copy_display_metadata(seq,self._snapshot)

    def describe(self) -> str:
        n = len(self.bases)
        preview = self.bases if n <= 12 else self.bases[:10] + "…"
        return f"Insert {n} bp ({preview}) at {self.position + 1}"

    def try_merge(self, other: Command) -> bool:
        if other.timestamp - self.timestamp > MERGE_WINDOW:
            return False
        end = self.position + len(self.bases)
        if isinstance(other, InsertCommand) and other.position == end and len(other.bases) <= 4:
            self.bases += other.bases
            self.timestamp = other.timestamp
            return True
        if isinstance(other, DeleteCommand) and other.end - other.start == 1 \
                and self.position <= other.start < end:
            k = other.start - self.position
            self.bases = self.bases[:k] + self.bases[k + 1:]
            self.timestamp = other.timestamp
            return True
        return False

    @property
    def cursor_after(self) -> int:
        return self.position + len(self.bases)


class DeleteCommand(Command):
    kind = "delete"

    def __init__(self, start: int, end: int):
        super().__init__()
        self.position = start
        self.start = start
        self.end = end
        self.removed = ""
        self._snapshot: Optional[Sequence] = None

    def apply(self, seq: Sequence):
        self._snapshot = seq.clone()
        self.removed = seq.delete_bases(self.start, self.end)

    def revert(self, seq: Sequence):
        if self._snapshot is None:
            return
        seq.seq = self._snapshot.seq
        seq.features = [f.copy() for f in self._snapshot.features]
        seq.primers = [type(p).from_dict(p.to_dict()) for p in self._snapshot.primers]
        copy_display_metadata(seq,self._snapshot)

    def describe(self) -> str:
        n = self.end - self.start
        preview = self.removed if len(self.removed) <= 12 else self.removed[:10] + "…"
        return f"Delete {n} bp ({preview}) at {self.start + 1}"

    def try_merge(self, other: Command) -> bool:
        if not isinstance(other, DeleteCommand) or other.timestamp - self.timestamp > MERGE_WINDOW:
            return False
        if other.end - other.start != 1:
            return False
        if other.start == self.start:                      # Delete key: same position
            self.removed += other.removed
            self.end += 1
            self.position = self.start
            self.timestamp = other.timestamp
            return True
        if other.end == self.start:                        # Backspace: position moves left
            self.removed = other.removed + self.removed
            self.start -= 1
            self.position = self.start
            self.timestamp = other.timestamp
            return True
        return False


class ReplaceCommand(Command):
    kind = "replace"

    def __init__(self, start: int, end: int, bases: str):
        super().__init__()
        self.position = start
        self.start = start
        self.end = end
        self.bases = normalize_dna(bases)
        self.removed = ""
        self._snapshot: Optional[Sequence] = None

    def apply(self, seq: Sequence):
        self._snapshot = seq.clone()
        self.removed = seq.delete_bases(self.start, self.end)
        seq.insert_bases(self.start, self.bases)

    def revert(self, seq: Sequence):
        if self._snapshot is None:
            return
        seq.seq = self._snapshot.seq
        seq.features = [f.copy() for f in self._snapshot.features]
        seq.primers = [type(p).from_dict(p.to_dict()) for p in self._snapshot.primers]
        copy_display_metadata(seq,self._snapshot)

    def describe(self) -> str:
        return f"Replace {self.end - self.start} bp with {len(self.bases)} bp at {self.start + 1}"

    @property
    def cursor_after(self) -> int:
        return self.start + len(self.bases)


@dataclass
class HistoryEntry:
    """One row in the History tab."""
    kind: str
    description: str
    position: int
    timestamp: float = field(default_factory=time.time)
    command: Optional[Command] = None   # None for non-undoable events (load)
    undone: bool = False

    @property
    def time_str(self) -> str:
        return time.strftime("%H:%M:%S", time.localtime(self.timestamp))

    @property
    def date_str(self) -> str:
        return time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(self.timestamp))


class DocumentCommand(Command):
    """Undoable annotation or document-property change."""
    def __init__(self, kind, description, mutate, position=0):
        super().__init__()
        self.kind, self.description, self.mutate = kind, description, mutate
        self.position = position
        self.before = None
        self.after = None

    def apply(self, seq):
        if self.after is None:
            self.before = seq.clone()
            self.mutate(seq)
            self.after = seq.clone()
        else:
            self._restore(seq, self.after)

    @staticmethod
    def _restore(seq, snapshot):
        from copy import deepcopy
        seq.__dict__.clear()
        seq.__dict__.update(deepcopy(snapshot.__dict__))

    def revert(self, seq):
        self._restore(seq, self.before)

    def describe(self):
        return self.description
