%  A script to test qqr, pqr and pqrBilinear (these are now wrappers around 
%  pqrGeneralized) and compare the results to the original QQR implementations.
%
%  Set origQQRPath to a checkout of the original QQR before running, e.g.
%     origQQRPath = '/path/to/QQRold';  testCompatibilityWrappers
%  The script copies the original qqr.m, pqr.m and pqrBilinear.m to a
%  temporary folder under the names qqr_orig, pqr_orig and pqrBilinear_orig.
%%
if ( ~exist('origQQRPath','var') )
  error('testCompatibilityWrappers: set origQQRPath to a v1.1 QQR checkout')
end
addpath('..')
setKroneckerToolsPath

tmp = tempname;  mkdir(tmp);            % MATLAB function to name a tmp directory
names = {'qqr','pqr','pqrBilinear'};    % list wrappers to test
for i=1:3
  s = fileread(fullfile(origQQRPath,[names{i} '.m']));
  s = regexprep(s,['=\s*' names{i} '\('],['= ' names{i} '_orig('],'once');
  fid = fopen(fullfile(tmp,[names{i} '_orig.m']),'w');  fwrite(fid,s);  fclose(fid);
end
addpath(tmp)

rng(4)
n = 4;  m = 2;
A = randn(n) - 2*eye(n);  B = randn(n,m);  Q = eye(n);  R = [2 0.3; 0.3 1];
N2 = 0.3*randn(n,n^2);  N3 = 0.2*randn(n,n^3);  N4 = 0.1*randn(n,n^4);

sym = @(c,d) kronMonomialSymmetrize(c,n,d);
relDiff = @(a,b) norm(a(:)-b(:))/max(norm(b(:)),eps);

% qqr
degree = 5;
[k1,v1] = qqr_orig(A,B,Q,R,N2,degree,false,'BartelsStewart');
[k2,v2] = qqr(A,B,Q,R,N2,degree);
for d=1:degree
  ek = relDiff(k2{d},sym(k1{d},d));  ev = relDiff(v2{d+1},v1{d+1});
  fprintf('qqr          degree %d: k %.1e  v %.1e\n',d,ek,ev);
  assert( ek<1e-10 && ev<1e-10 )
end

% pqr
N = {[], N2, N3, N4};
[k1,v1] = pqr_orig(A,B,Q,R,N,degree,'BartelsStewart',false);
[k2,v2] = pqr(A,B,Q,R,N,degree,[],false);
for d=1:degree
  ek = relDiff(k2{d},sym(k1{d},d));  ev = relDiff(v2{d+1},v1{d+1});
  fprintf('pqr          degree %d: k %.1e  v %.1e\n',d,ek,ev);
  assert( ek<1e-10 && ev<1e-10 )
end

% pqrBilinear (the original needs three Nxu terms at degree 4)
degree = 5;
Nxu = {0.2*randn(n,n*m), 0.1*randn(n,n^2*m), 0.05*randn(n,n^3*m)};
Nuu = 0.1*randn(n,m^2);
[k1,v1] = pqrBilinear_orig(A,B,Q,R,{[],N2,N3},Nxu,Nuu,degree,'BartelsStewart',false);
[k2,v2] = pqrBilinear(A,B,Q,R,{[],N2,N3},Nxu,Nuu,degree);
for d=1:degree
  ek = relDiff(k2{d},sym(k1{d},d));  ev = relDiff(v2{d+1},v1{d+1});
  fprintf('pqrBilinear  degree %d: k %.1e  v %.1e\n',d,ek,ev);
  assert( ek<1e-10 && ev<1e-10 )
end

rmpath(tmp)     % the tmp folder should be removed on closing MATLAB
