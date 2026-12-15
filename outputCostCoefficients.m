function [Q,R,S] = outputCostCoefficients(H,R_2,maxDegree)
%outputCostCoefficients Polynomial running cost coefficients from an output map.
%
%  For a running cost defined by a polynomial output y = h(x,u),
%
%     \ell(x,u) = ||h(x,u)||^2 + u'*R_2*u,
%
%  with
%
%     h(x,u) = C*x + D*u + sum_{i+j>=2} H{i+1,j+1}*kron(x^(i),u^(j)),   (*)
%
%  this function returns the Kronecker coefficients accepted by pqrGeneralized,
%
%     \ell(x,u) = sum_d Q{d}*x^(d) + sum_d R{d}*u^(d)
%               + sum_{a,b>=1} S{a,b}*kron(x^(a),u^(b)),
%
%  where x^(d) = kron(x,...,x) has d copies of x.  Here H{2,1} = C and
%  H{1,2} = D.  Each product of two output terms in (*) has the form
%
%     (H_ij z_ij)'*(H_kl z_kl) = vec(H_ij'*H_kl)'*kron(z_kl,z_ij),
%     z_ij = kron(x^(i),u^(j)),
%
%  and is reordered so that the state factors come first (using a perfect 
%  shuffle of the Kronecker factors) and added to the coefficient of
%  kron(x^(i+k),u^(j+l)).  All coefficients are then symmetrized in the x
%  indices and in the u indices.  In particular
%
%     Q{2}   = vec(C'*C)',   
%     R{2}   = vec(D'*D + R_2)',
%     S{1,1} = coefficient row of 2*x'*C'*D*u
%            ( = 2*reshape(N.',1,n*m) with N = C'*D, the N of lqr not pqr).
%
%  Usage:  [Q,R,S] = outputCostCoefficients(H,R_2,maxDegree);
%
%  Inputs:
%     H          cell array of output coefficients: H{i+1,j+1} has size
%                [p, n^i*m^j] and multiplies kron(x^(i),u^(j)).  Empty
%                entries are absent terms.  H{1,1} (a constant) must be
%                empty or zero.
%     R_2        control weight of size [m,m] (use zeros(m) if the output
%                already penalizes u through D; the R{2} = R_2 + ...  must 
%                be positive definite for pqrGeneralized/Al'Breckt to start)
%     maxDegree  (optional) the highest total degree kept (default: all).
%                pqrGeneralized(...,degree) uses cost terms up to degree+1.
%
%  Outputs:
%     Q,R,S      cell arrays of coefficient rows, Q{d} is [1,n^d], R{d} is
%                [1,m^d] and S{a,b} is [1,n^a*m^b] (see pqrNormalizeCost)
%
%  Author: Jeff Borggaard, Virginia Tech
%
%  License: MIT
%
%  Version: 2.0.0
%
%  Part of the QQR library.
%%

  if ( nargin<3 || isempty(maxDegree) )
    maxDegree = Inf;
  end

  m = size(R_2,1);
  validateattributes(R_2,{'numeric'},{'size',[m,m]});

  if ( ~isempty(H{1,1}) && any(H{1,1}(:)~=0) )
    error('outputCostCoefficients: h(0,0) must be zero (H{1,1} is not)')
  end

  %  infer n and p from the first state-dependent term
  n = 0;  p = 0;
  for i=1:size(H,1)-1
    for j=0:size(H,2)-1
      if ( ~isempty(H{i+1,j+1}) )
        p = size(H{i+1,j+1},1);
        n = round((size(H{i+1,j+1},2)/m^j)^(1/i));
        break
      end
    end
    if ( n>0 ), break, end
  end
  if ( n==0 )
    error('outputCostCoefficients: h must depend on x')
  end

  %  list the nonzero output terms and check their sizes
  terms = {};
  for i=0:size(H,1)-1
    for j=0:size(H,2)-1
      if ( i+j==0 || isempty(H{i+1,j+1}) ), continue, end
      validateattributes(H{i+1,j+1},{'numeric'},{'size',[p,n^i*m^j]});
      terms{end+1} = struct('i',i,'j',j,'H',full(double(H{i+1,j+1}))); %#ok
    end
  end

  Q = {};  R = {};  S = {};
  for s=1:length(terms)
    for t=1:length(terms)
      i = terms{s}.i;  j = terms{s}.j;      % z_ij = kron(x^(i),u^(j))
      k = terms{t}.i;  l = terms{t}.j;      % z_kl
      a = i+k;  b = j+l;
      if ( a+b>maxDegree ), continue, end

      %  vec(M)' multiplies kron(x^(k),u^(l),x^(i),u^(j)); in column-major
      %  order its dimensions are reversed: [m^j, n^i, m^l, n^k].
      M   = terms{s}.H.'*terms{t}.H;
      T   = reshape(M,[m^j, n^i, m^l, n^k]);
      row = reshape(permute(T,[1,3,2,4]),1,[]);  % kron(x^(k),x^(i),u^(l),u^(j))

      if ( b==0 )
        Q = addToCell(Q,{a},row);
      elseif ( a==0 )
        R = addToCell(R,{b},row);
      else
        S = addToCell(S,{a,b},row);
      end
    end
  end

  R = addToCell(R,{2},reshape(R_2,1,m^2));

  %  symmetrize in the x indices and in the u indices
  for d=1:length(Q)
    if ( ~isempty(Q{d}) ), Q{d} = kronMonomialSymmetrize(Q{d},n,d); end
  end
  for d=1:length(R)
    if ( ~isempty(R{d}) ), R{d} = kronMonomialSymmetrize(R{d},m,d); end
  end
  for a=1:size(S,1)
    for b=1:size(S,2)
      if ( isempty(S{a,b}) ), continue, end
      T = reshape(S{a,b},m^b,n^a);          % T(iu,ix), u index fastest
      for r=1:m^b
        T(r,:) = kronMonomialSymmetrize(T(r,:),n,a);
      end
      for c=1:n^a
        T(:,c) = kronMonomialSymmetrize(T(:,c),m,b);
      end
      S{a,b} = reshape(T,1,[]);    % vec and transpose
    end
  end

end % function outputCostCoefficients


function [C] = addToCell(C,idx,M)
%addToCell  C{idx{:}} = C{idx{:}} + M, extending the cell array if needed.
  if ( length(idx)==1 )
    if ( length(C)<idx{1} || isempty(C{idx{1}}) )
      C{idx{1}} = M;
    else
      C{idx{1}} = C{idx{1}} + M;
    end
  else
    if ( size(C,1)<idx{1} || size(C,2)<idx{2} || isempty(C{idx{1},idx{2}}) )
      C{idx{1},idx{2}} = M;
    else
      C{idx{1},idx{2}} = C{idx{1},idx{2}} + M;
    end
  end
end % function addToCell
