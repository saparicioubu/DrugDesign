"""Lightweight UI smoke test in environments where Streamlit itself is unavailable.
Checks default UI paths only; does not replace running the real web server.
"""
import sys, types, pathlib, importlib.util
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
class State(dict):
    def __getattr__(self,key):
        if key in self:return self[key]
        raise AttributeError(key)
    def __setattr__(self,key,value):self[key]=value
class Context:
    def __enter__(self):return self
    def __exit__(self,*args):pass
class Config:
    def __getattr__(self,key):return lambda *args,**kwargs:None
class FakeStreamlit(types.ModuleType):
    sidebar=Context()
    column_config=Config()
    session_state=State()
    def __enter__(self):return self
    def __exit__(self,*args):pass
    def set_page_config(self,*args,**kwargs):pass
    def tabs(self,labels):return [self for _ in labels]
    def columns(self,n,**kwargs):return [self for _ in (range(n) if isinstance(n,int) else n)]
    def expander(self,*args,**kwargs):return self
    def data_editor(self,data,*args,**kwargs):return data
    def number_input(self,*args,**kwargs):return kwargs.get('value',0)
    def slider(self,*args,**kwargs):return args[3] if len(args)>3 else kwargs.get('value',0)
    def selectbox(self,label,options,**kwargs):return list(options)[0] if options else None
    def multiselect(self,label,options,**kwargs):return kwargs.get('default',[])
    def radio(self,label,options,**kwargs):return list(options)[0]
    def checkbox(self,*args,**kwargs):return kwargs.get('value',False)
    def text_input(self,*args,**kwargs):
        value=kwargs.get('value','')
        if 'key' in kwargs:self.session_state[kwargs['key']]=value
        return value
    def text_area(self,*args,**kwargs):return kwargs.get('value','')
    def file_uploader(self,*args,**kwargs):return None
    def button(self,*args,**kwargs):return False
    def __getattr__(self,key):
        return lambda *args,**kwargs:None

def test_first_render_without_streamlit_installed(monkeypatch):
    fake=FakeStreamlit('streamlit')
    monkeypatch.setitem(sys.modules,'streamlit',fake)
    spec=importlib.util.spec_from_file_location('drug_studio_ui_smoke',ROOT/'app.py')
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    assert len(fake.session_state.molecules)==1
    assert fake.session_state.molecules.iloc[0]['Name']=='Donepezil (reference)'