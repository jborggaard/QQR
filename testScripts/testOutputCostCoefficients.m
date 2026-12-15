%  A script to test outputCostCoefficients, a utility that converts a control
%  cost of the form
%     ||h(x,u)||^2 + u'*R0*u
%  where h(x,u) = H{2,1}x + H{1,2}u + H{3,1}x^{\otimes 2} + H{2,2}x\otimes u ...
%  to a form l(x,u) = x' Q2 x + x' N u + u R2 u + Q{3} x^{\otimes 3} + ...
%                   + R{3} u^{\otimes 3} + sum_{a,b>=1} S{a,b}*kron(x^(a),u^(b))
%
%  The tests build randomly generated coefficients for H{*,*} and test some
%  of the low degree coefficients that are generated.
%
%  With truncation at maxDegree, the error is of degree maxDegree+1.
%  
%  The quadratic part matches C'*C, D'*D + R0 and the lqr cross term C'*D.
%  
%  The spacecraft output e = C1*x + D12*u (Zheng and Wu): the cross term
%  makes the optimal feedback exactly linear, so pqrGeneralized must return
%     k{1} = -lqr(A,B,C1'*C1,D12'*D12,C1'*D12) and k{d} = 0 for d >= 2.
%
%  Requires the KroneckerTools repository (see setKroneckerToolsPath).
%%
clear
addpath('..')
setKroneckerToolsPath
addpath(fullfile(fileparts(which('pqrGeneralized')),'..','KroneckerTools','src'),'-begin')  % repackaged KroneckerTools must shadow the public one

%% 1. random output map
rng(2)
n = 3;  m = 2;  p = 2;
H = cell(4,4);
H{2,1} = randn(p,n);           % C
H{1,2} = randn(p,m);           % D
H{3,1} = randn(p,n^2);
H{2,2} = randn(p,n*m);
H{1,3} = randn(p,m^2);
H{4,1} = randn(p,n^3);
H{2,3} = randn(p,n*m^2);
H{1,4} = randn(p,m^3);
R0 = [1 0.2; 0.2 2];

h = @(x,u) H{2,1}*x + H{1,2}*u + H{3,1}*kron(x,x) + H{2,2}*kron(x,u) ...
         + H{1,3}*kron(u,u) + H{4,1}*kron(kron(x,x),x) ...
         + H{2,3}*kron(x,kron(u,u)) + H{1,4}*kron(kron(u,u),u);

[Q,R,S] = outputCostCoefficients(H,R0);
for trial=1:5
  x = randn(n,1);  u = randn(m,1);
  ellExact = norm(h(x,u))^2 + u.'*R0*u;
  ell      = runningCost(x,u,Q,R,S);
  err = abs(ell-ellExact)/abs(ellExact);
  fprintf('random output map, trial %d: relative error %g\n',trial,err);
  assert( err<1e-12 )
end
assert( length(R)==6 && ~isempty(R{6}) )      % pure u^(6) term from H{1,4}
fprintf('\n')

%% calculate truncation at maxDegree
maxDegree = 5;  (up to 5)
[Qt,Rt,St] = outputCostCoefficients(H,R0,maxDegree);
x0 = randn(n,1);  u0 = randn(m,1);
e = zeros(1,2);  scales = [0.02 0.01];
for i=1:2
  x = scales(i)*x0;  u = scales(i)*u0;
  e(i) = abs(runningCost(x,u,Qt,Rt,St) - norm(h(x,u))^2 - u.'*R0*u);
end
rate = log2(e(1)/e(2));
fprintf('truncated at degree %d: error decays like |z|^%4.2f (theoretically %d)\n\n',...
        maxDegree,rate,maxDegree+1);
assert( abs(rate-(maxDegree+1))<0.2 )

%% test the quadratic part
C = H{2,1};  D = H{1,2};
[~,~,~,Q2,R2,N] = pqrNormalizeCost(Q,R,S,n,m);
assert( norm(Q2-C.'*C)<1e-13 )
assert( norm(R2-(D.'*D+R0))<1e-13 )
assert( norm(N-C.'*D)<1e-13 )

%% 4. the spacecraft output with a cross term
a  = 0.5;  mu = 0.5;  n = 4;  m = 2;
A = [0 a*mu 0 0; -a*mu 0 0 0; 0.5 0 0 mu; 0 0.5 -mu 0];
B = [eye(2); zeros(2)];
idx3 = @(i,j,l) (i-1)*n^2 + (j-1)*n + l;
N3 = zeros(n,n^3);
N3(3,idx3(1,3,3)) =  0.5;   N3(3,idx3(1,4,4)) = -0.5;   N3(3,idx3(2,3,4)) = 1;
N3(4,idx3(2,4,4)) =  0.5;   N3(4,idx3(2,3,3)) = -0.5;   N3(4,idx3(1,3,4)) = 1;
Nxx = {[], [], N3};

C1  = diag([1 1 0.5 0.5]);
D12 = [0 0; 0 0; 0.8 0; 0 0.8];
Hs = cell(2,2);  Hs{2,1} = C1;  Hs{1,2} = D12;
degree = 5;
[Qs,Rs,Ss] = outputCostCoefficients(Hs,zeros(m),degree+1);

[k,v] = pqrGeneralized([],A,B,Qs,Rs,Nxx,[],[],degree,[],false,'lqr',Ss);
K1 = lqr(A,B,C1.'*C1,D12.'*D12,C1.'*D12);
fprintf('spacecraft: |k{1} + lqr gain| = %g\n',norm(k{1}+K1));
assert( norm(k{1}+K1)<1e-10*norm(K1) )
for d=2:degree
  fprintf('spacecraft: |k{%d}| = %g   (|v{%d}| = %g)\n',d,norm(k{d}),d+1,norm(v{d+1}));
  assert( norm(k{d})<1e-10 )
end
