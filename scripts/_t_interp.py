import sys
print('PYTHONPATH env:', __import__('os').environ.get('PYTHONPATH'))
print('site-packages hooks:', [m for m in sys.modules if 'site' in m][:5])
print('builtins len:', len, 'len is id', id(len))
print('bool:', bool, id(bool))
print('range:', range, id(range))
print('list is builtin list?', list is __builtins__.list)