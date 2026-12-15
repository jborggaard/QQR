%  A script to test the pqrGeneralized function
%
%  A random descriptor system with Nxx, Nxu and Nuu terms: the HJB and
%  control residuals must vanish through the computed degree.
%       ( for now, E must be invertible, we will implement the index
%         reduction in Adjerid and Borggaard for Stokes-type index-2 DAEs
%         at a later time )
%  
%  With E = I and only Nxx terms, the result must agree with pqr.
%  
%  With E = I and a quadratic Nuu term, the result must agree with
%     pqrBilinear (after symmetrizing its feedback coefficients).
%
%  Requires the KroneckerTools repository (see setKroneckerToolsPath).
%%
clear
addpath('..')
setKroneckerToolsPath
addpath(fullfile(fileparts(which('pqrGeneralized')),'..','KroneckerTools','src'),'-begin')  % repackaged KroneckerTools must shadow the public one

%% Set problem sizes and approximation degree
n = 3;
m = 2;
degree = 6;

%% Generate a random "descriptor" problem   (no index reduction just inversion)
rng(1)
A = randn(n,n) - 2*eye(n);
B = randn(n,m);
E = eye(n) + 0.3*randn(n,n);
Q = eye(n);
R = [2 0.3; 0.3 1];

Nxx = {[], 0.3*randn(n,n^2), 0.2*randn(n,n^3)};
Nxu = {0.2*randn(n,n*m), 0.1*randn(n,n^2*m)};
Nuu = {[], 0.1*randn(n,m^2)};

[k,v] = pqrGeneralized(E,A,B,Q,R,Nxx,Nxu,Nuu,degree);

%% first test: the residual coefficients vanish through the computed degree
C = hjbResidualCoefficients(k,v,E,A,B,Q,R,Nxx,Nxu,Nuu);
for d=2:degree+1
  fprintf('HJB residual,          degree %d: %g\n',d,norm(C{d}));
  assert( norm(C{d})<1e-12 )
end
fprintf('HJB truncation error,  degree %d: %g\n\n',degree+2,norm(C{degree+2}));

C = controlResidualCoefficients(k,v,E,A,B,R,Nxx,Nxu,Nuu);
for d=1:degree
  fprintf('control residual, degree %d: %g\n',d,norm(C{d}));
  assert( norm(C{d})<1e-12 )
end

x = 0.1*randn(n,1);
[res,scale] = hjbResidual(x,k,v,E,A,B,Q,R,Nxx,Nxu,Nuu);
fprintf('relative HJB residual at a random x: %g\n\n',res/scale);

%% second test: agreement with pqr when E = I and only Nxx is present
[k1,v1] = pqr(A,B,Q,R,Nxx,degree,'BartelsStewart',false);
[k2,v2] = pqrGeneralized([],A,B,Q,R,Nxx,[],[],degree);
for d=1:degree
  err = norm(k1{d}-k2{d})/norm(k1{d});
  fprintf('pqr vs pqrGeneralized, k{%d}: %g\n',d,err);
  assert( err<1e-10 )
end
fprintf('\n')

%% third test: agreement with pqrBilinear when E = I and Nuu is quadratic
NxuB = [Nxu, {0.05*randn(n,n^3*m)}];  % pqrBilinear expects Nxu{3} for degree 4
[k1,v1] = pqrBilinear(A,B,Q,R,Nxx,NxuB,Nuu{2},degree,'BartelsStewart',false);
[k2,v2] = pqrGeneralized([],A,B,Q,R,Nxx,NxuB,Nuu{2},degree);
for d=1:degree
  k1d = k1{d};
  for l=1:m
    k1d(l,:) = kronMonomialSymmetrize(k1d(l,:),n,d);
  end
  err = norm(k1d-k2{d})/norm(k2{d});
  fprintf('pqrBilinear vs pqrGeneralized, k{%d}: %g\n',d,err);
  assert( err<1e-10 )
end
fprintf('\n')

%% fourth test: every Kronecker sum solver gives the same feedback
solvers = {'dense','bartels-stewart','spectral'};
if ( exist('lyapunov_recursive','file') || exist('laplace_recursive','file') )
  solvers{end+1} = 'tensor-recursive';
end
[kRef,vRef] = pqrGeneralized(E,A,B,Q,R,Nxx,Nxu,Nuu,degree,'dense');
for i=2:length(solvers)
  [k2,v2] = pqrGeneralized(E,A,B,Q,R,Nxx,Nxu,Nuu,degree,solvers{i});
  err = 0;
  for d=1:degree
    err = max(err,norm(k2{d}-kRef{d})/norm(kRef{d}));
  end
  fprintf('%s vs dense solver, largest relative difference in k: %g\n',solvers{i},err);
  assert( err<1e-10 )
end
fprintf('\n')

%% fifth test: every LQR method gives the same feedback
methods = {'schur','lqr','care'};
[kRef,vRef] = pqrGeneralized(E,A,B,Q,R,Nxx,Nxu,Nuu,degree,[],false,'schur');
for i=2:length(methods)
  [k2,v2] = pqrGeneralized(E,A,B,Q,R,Nxx,Nxu,Nuu,degree,[],false,methods{i});
  err = 0;
  for d=1:degree
    err = max(err,norm(k2{d}-kRef{d})/norm(kRef{d}));
  end
  fprintf('%s vs schur LQR method, largest relative difference in k: %g\n',methods{i},err);
  assert( err<1e-10 )
end
fprintf('\n')

%% sixth test: polynomial running cost with cross terms
Qp = {[], Q, 0.1*randn(1,n^3), 0.1*abs(randn(1,n^4))};
Rp = {[], R, 0.05*randn(1,m^3)};
Sp = cell(2,2);
Sp{1,1} = 0.1*randn(n,m);                % means 2*x'*Sp{1,1}*u
Sp{2,1} = 0.05*randn(1,n^2*m);
Sp{1,2} = 0.05*randn(1,n*m^2);

[k,v] = pqrGeneralized(E,A,B,Qp,Rp,Nxx,Nxu,Nuu,degree,[],false,[],Sp);

C = hjbResidualCoefficients(k,v,E,A,B,Qp,Rp,Nxx,Nxu,Nuu,Sp);
for d=2:degree+1
  fprintf('polynomial cost: HJB residual,     degree %d: %g\n',d,norm(C{d}));
  assert( norm(C{d})<1e-12 )
end
C = controlResidualCoefficients(k,v,E,A,B,Rp,Nxx,Nxu,Nuu,Sp);
for d=1:degree
  fprintf('polynomial cost: control residual, degree %d: %g\n',d,norm(C{d}));
  assert( norm(C{d})<1e-12 )
end
fprintf('\n')

%  an independent check: evaluate f directly, v_x and f_u by complex-step
%  differentiation (exact for polynomials, no step-size error) and
%  the cost directly (runningCost).  The residuals must decay like
%  |x|^(degree+2) (HJB) and |x|^(degree+1) (control).
f = @(x,u) E\(A*x + B*u + Nxx{2}*kron(x,x) + Nxx{3}*kron(kron(x,x),x) ...
              + Nxu{1}*kron(x,u) + Nxu{2}*kron(kron(x,x),u) + Nuu{2}*kron(u,u));
x0 = randn(n,1);  x0 = x0/norm(x0);
h  = 1e-30;                    % complex step: exact for polynomials
scales = [0.1 0.05];        % residual above rounding, still in the asymptotic range
hjb = zeros(size(scales));  sta = hjb;
for i=1:length(scales)
  x  = scales(i)*x0;
  u  = kronPolyEval(k,x,degree);
  vx = zeros(1,n);
  for j=1:n
    e = zeros(n,1);  e(j) = 1i*h;
    vx(j) = imag(kronPolyEval(v,x+e,degree+1))/h;
  end
  fu = zeros(n,m);
  for l=1:m
    e = zeros(m,1);  e(l) = 1i*h;
    fu(:,l) = imag(f(x,u+e))/h;
  end
  [ell,ellu] = runningCost(x,u,Qp,Rp,Sp);
  hjb(i) = abs(vx*f(x,u) + ell);
  sta(i) = norm(vx*fu + ellu);
end
rateHJB = log2(hjb(1)/hjb(2));
rateSta = log2(sta(1)/sta(2));
fprintf('finite difference check: HJB decay rate %4.2f (expect %d), control %4.2f (expect %d)\n',...
        rateHJB,degree+2,rateSta,degree+1);
assert( rateHJB>degree+1.5 && rateSta>degree+0.5 )
fprintf('\n')

%% last two tests: a matrix cross term matches lqr(A,B,Q,R,N)
Nlqr = 0.1*randn(n,m);
[k2,v2] = pqrGeneralized([],A,B,Q,R,Nxx,[],[],2,[],false,'lqr',Nlqr);
[K1,P1] = lqr(A,B,Q,R,Nlqr);
assert( norm(k2{1}+K1)<1e-12*norm(K1) )
[k3,v3] = pqrGeneralized([],A,B,Q,R,Nxx,[],[],2,[],false,'schur',Nlqr);
assert( norm(k3{1}+K1)<1e-10*norm(K1) && norm(k3{2}-k2{2})<1e-10*norm(k2{2}) )

%% and struct input gives the same result as cell input
Qs = struct('Q2',Qp{2},'Q3',Qp{3},'Q4',Qp{4});
Rs = struct('R2',Rp{2},'R3',Rp{3});
Ss = struct('S1_1',Sp{1,1},'S2_1',Sp{2,1},'S1_2',Sp{1,2});
[k2,v2] = pqrGeneralized(E,A,B,Qs,Rs,Nxx,Nxu,Nuu,degree,[],false,[],Ss);
for d=1:degree
  assert( norm(k2{d}-k{d})<1e-14*max(1,norm(k{d})) )
end
fprintf('struct and cell cost inputs agree\n');
