%  A script to test the pqr function vs the previous implementation.

%
%% Set problem sizes and approximation degree
n = 12;
m = 4;

degree = 5;

%
%% Generate random problem
rng('default')
A = rand(n,n);
B = rand(n,m);
Q = sprandsym(n,0.5,0.1,1);
R = sprandsym(m,0.5,0.5,1);

N = cell(1,degree);
for d=1:degree
  N{d} = rand(n,n^d);
end

% use the interface to pqrGeneralized
[k,v] = pqr(A,B,Q,R,N,degree,'BartelsStewart');

% use the old implementation
[kOld,vOld] = pqrOld(A,B,Q,R,N,degree);

for d=1:degree
  fprintf('Degree %d: rel_kError=%g, rel_vError=%g\n',...
           d,norm(k{d}-kOld{d})/norm(k{d}+0.001),norm(v{d+1}-vOld{d+1})/norm(v{d+1}));
end