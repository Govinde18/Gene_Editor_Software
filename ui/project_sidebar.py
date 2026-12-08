"""Read-only folder browser plus open-document navigation."""
import os
from PySide6.QtWidgets import (QWidget, QVBoxLayout, QLabel, QLineEdit, QListWidget,
                              QTreeView, QFileSystemModel, QPushButton, QFileDialog, QSizePolicy,QFrame,QHBoxLayout)
from PySide6.QtCore import Signal, Qt, QDir

class ProjectSidebar(QWidget):
    path_requested = Signal(str)
    open_requested = Signal()
    document_requested = Signal(int)
    save_all_requested=Signal()
    review_modified_requested=Signal()
    project_search_requested=Signal()
    def __init__(self, parent=None):
        super().__init__(parent)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(10, 12, 10, 10)
        self.modified_banner=QFrame();self.modified_banner.setObjectName("modifiedBanner")
        banner_layout=QVBoxLayout(self.modified_banner);banner_layout.setContentsMargins(8,8,8,8)
        self.modified_label=QLabel();self.modified_label.setWordWrap(True);banner_layout.addWidget(self.modified_label)
        buttons=QHBoxLayout()
        for title,signal in (("Save All",self.save_all_requested),("Review…",self.review_modified_requested)):
            button=QPushButton(title);button.clicked.connect(lambda checked=False,signal=signal:signal.emit());buttons.addWidget(button)
        banner_layout.addLayout(buttons);layout.addWidget(self.modified_banner);self.modified_banner.hide()
        import ui.theme as theme
        theme.subscribe(self._style_modified);self._style_modified()
        self.folder_label=QLabel("No folder opened")
        layout.addWidget(self.folder_label)
        self.hint=QLabel("Project files and subfolders will be shown here.")
        self.hint.setWordWrap(True);self.hint.setProperty("role","dim")
        layout.addWidget(self.hint)
        open_folder=QPushButton("Open Folder…");open_folder.setProperty("primary","true")
        open_folder.clicked.connect(self.choose_folder);layout.addWidget(open_folder)
        open_file=QPushButton("Open File…");open_file.clicked.connect(self.open_requested.emit);layout.addWidget(open_file)
        search=QPushButton("Search Project…");search.clicked.connect(lambda:self.project_search_requested.emit());layout.addWidget(search)
        layout.addSpacing(14)
        self._documents_label=QLabel("OTHER OPEN FILES")
        self.documents = QListWidget()
        self.documents.setMinimumHeight(100)
        self.documents.itemClicked.connect(lambda item: self.document_requested.emit(self.documents.row(item)))
        self.filter = QLineEdit()
        self.filter.setPlaceholderText("Filter sequence files...")
        self.filter.textChanged.connect(self.filter_files)
        layout.addWidget(self.filter)
        self.filter.hide()
        self.model = QFileSystemModel(self)
        self.model.setReadOnly(True)
        self.model.setFilter(QDir.AllDirs | QDir.Files | QDir.NoDotAndDotDot)
        self.model.setNameFilterDisables(False)
        self.tree = QTreeView()
        self.tree.setModel(self.model)
        self.tree.setHeaderHidden(True)
        for column in range(1, 4): self.tree.hideColumn(column)
        self.tree.doubleClicked.connect(self.open_index)
        layout.addWidget(self.tree, 1)
        self.folder = ""
        self.filter_files("")
        self.tree.hide()
        layout.addWidget(self._documents_label)
        layout.addWidget(self.documents,1)
        for label in self.findChildren(QLabel):
            label.setSizePolicy(QSizePolicy.Preferred,QSizePolicy.Maximum)
    def choose_folder(self):
        path = QFileDialog.getExistingDirectory(self, "Open project folder", self.folder or os.path.expanduser("~"))
        if path: self.set_folder(path)
    def set_folder(self, path):
        self.folder = path
        self.folder_label.setText(os.path.basename(os.path.normpath(path)))
        self.filter.show()
        self.model.setRootPath(path)
        self.tree.setRootIndex(self.model.index(path))
        self.tree.show()
        self.hint.hide()
    def filter_files(self, text):
        extensions = ["ab1", "abi", "gge", "ggp", "faa", "dna", "gb", "gbk", "genbank", "gbff", "fa", "fasta", "fna", "seq",'ggrna','frn','ggealign','ggecollection','embl','fastq','fq','gp','genpept','swiss','aln','sto','phy','nex','afa']
        self.model.setNameFilters([f"*{text}*.{ext}" for ext in extensions])
    def open_index(self, index):
        path = self.model.filePath(index)
        if os.path.isfile(path): self.path_requested.emit(path)
    def update_documents(self, titles, current):
        self.documents.clear()
        self.documents.addItems(titles)
        self.documents.setCurrentRow(current)

    def update_modified(self,count):
        self.modified_label.setText(f"{count} document{'s' if count!=1 else ''} with unsaved changes")
        self.modified_banner.setVisible(count>0)

    def _style_modified(self):
        import ui.theme as theme
        background="#4b3a19" if theme.is_dark() else "#fff0c2"
        self.modified_banner.setStyleSheet(f"QFrame#modifiedBanner {{background:{background}; border:1px solid {theme.c('warning')}; border-radius:5px;}}")
