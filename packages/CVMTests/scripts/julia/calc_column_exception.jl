#name: Julia Calc Column Exception
#description: fails on 0, returns x + 1 otherwise
#language: julia
#input: int x
#output: int y

if x == 0
  error("exception")
end
y = x + 1
