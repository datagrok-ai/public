//name: NodeJS Calc Column Exception
//description: fails on 0, returns x + 1 otherwise
//language: nodejs
//input: int x
//output: int y

if (x === 0)
  throw 'exception';
y = x + 1;
