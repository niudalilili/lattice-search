import sys, importlib
print(sys.executable)
print('sitecustomize:', 'sitecustomize' in sys.modules)
try:
    import sitecustomize
    print('sitecustomize file:', getattr(sitecustomize, '__file__', None))
except Exception as e:
    print('no sitecustomize', e)
print('meta_path:', [type(f).__name__ + ':' + str(getattr(f, 'name', '')) for f in sys.meta_path])
import importlib.util
for name in ('pth', 'usercustomize'):
    print(name, 'in modules:', name in sys.modules)