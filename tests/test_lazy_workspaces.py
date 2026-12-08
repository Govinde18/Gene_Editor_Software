import os,unittest
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from PySide6.QtWidgets import QApplication,QTabWidget,QLineEdit
from ui.lazy_workspaces import LazyTabPages

class LazyWorkspaceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def pages(self):
        tabs=QTabWidget();self.addCleanup(tabs.close);calls=[]
        def make(i):calls.append(i);return QLineEdit('Draft '+str(i))
        pages=LazyTabPages(tabs,[(str(i),lambda i=i:make(i)) for i in range(4)]);return tabs,pages,calls
    def test_only_first_page_is_created_until_selected(self):
        tabs,pages,calls=self.pages();self.assertEqual(calls,[0]);tabs.setCurrentIndex(2)
        self.assertEqual(calls,[0,2]);self.assertIs(tabs.currentWidget(),pages[2]);self.assertEqual(pages.current_slot(),2)
    def test_switching_preserves_cached_controls(self):
        tabs,pages,calls=self.pages();pages[0].setText('Changed draft');pages.select(3);pages.select(0)
        self.assertEqual(pages[0].text(),'Changed draft');self.assertEqual(calls,[0,3]);self.assertEqual(len(pages),4)
    def test_returned_pages_keep_family_identity_after_tab_reinsertion(self):
        tabs,pages,calls=self.pages();first=pages[0];tabs.removeTab(0);tabs.insertTab(0,first,'Renamed');tabs.setCurrentIndex(0)
        self.assertEqual(pages.current_slot(),0);self.assertIs(pages[0],first)

if __name__=='__main__':unittest.main()
