#name: R Calc Column Exception
#description: fails on 0, returns x + 1 otherwise
#language: r
#input: int x
#output: int y

if (x == 0) stop('exception')
y <- x + 1
