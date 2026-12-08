p = 'D:/Objet/2026/ai/rsa/notes/experiments.md'
data = open(p, 'rb').read()
print('bytes', len(data))
try:
    text = data.decode('utf-8')
    print('utf-8 OK, chars', len(text))
    print(text.splitlines()[0][:40])
    print(text.splitlines()[4][:60])
except UnicodeDecodeError as exc:
    print('NOT utf-8:', exc)