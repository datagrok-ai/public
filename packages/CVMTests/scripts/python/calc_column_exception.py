#name: Python Calc Column Exception
#description: fails on 0, returns x + 1 otherwise
#language: python
#input: int x
#output: int y

if x == 0:
    raise Exception('exception')
y = x + 1
