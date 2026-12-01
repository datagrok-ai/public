//name: NodeJS Kernel Pid
//description: returns the process id of the kernel it runs in; fails when asked to
//language: nodejs
//input: bool fail
//output: int pid

if (fail)
  throw new Error('exception');
pid = process.pid;
