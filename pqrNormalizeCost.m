function [Q,R,S,Q2,R2,N] = pqrNormalizeCost(Q,R,S,n,m)
%pqrNormalizeCost Validates a polynomial running cost and put in Kronecker form.
%
%  The running cost is
%
%     \ell(x,u) = sum_{d>=2} Q{d}*x^(d) + sum_{d>=2} R{d}*u^(d)
%               + sum_{a,b>=1} S{a,b}*kron(x^(a),u^(b)),
%
%  where x^(d) = kron(x,kron(x,...,x)) has d copies of x.  On output every
%  term is a coefficient row:  
%        Q{d}   is 1-by-n^d, 
%        R{d}   is 1-by-m^d, and
%        S{a,b} is 1-by-n^a*m^b.
%
%  Usage:  [Q,R,S,Q2,R2,N] = pqrNormalizeCost(Q,R,S,n,m);
%
%  Inputs (each may be given in any of the forms below):
%     Q - state cost.  
%           - An n-by-n matrix means x'*Q*x (as in lqr).  
%           - A cell array where Q{d} has size [1,n^d] 
%             (Q{2} may also be n-by-n; Q{1} is ignored).  
%           - A struct with fields labeled by degree, e.g. Q.Q2, Q.Q3.
%
%     R - control cost.  
%           - An m-by-m matrix means u'*R*u.  
%           - A cell array has R{d} of size [1,m^d] 
%             (R{2} may also be m-by-m; R{1} is ignored).
%           - A struct with fields labeled by degree, e.g. R.R2, R.R3.
%         The quadratic term R{2} is required and must be positive definite.
%
%     S - (optional) cross-terms.  
%           - An n-by-m matrix means 2*x'*S*u (the N argument of lqr).  
%           - A cell array has S{a,b} of size [1,n^a*m^b] multiplying 
%             kron(x^(a),u^(b)) 
%             (S{1,1} may also be n-by-m, again meaning 2*x'*S{1,1}*u).
%           - A struct has fields S<a>_<b>, e.g. S.S1_1, S.S2_1.  
%         Input [] if unused.
%
%     n,m  the number of states and controls
%
%  Outputs:
%     Q,R,S     the cost terms as cell arrays of coefficient rows
%     Q2,R2,N   the quadratic part as matrices, so that the LQR problem is
%               x'*Q2*x + u'*R2*u + 2*x'*N*u  (Q2, R2 symmetric)
%
%             ** This N is for the bilinear running cost, NOT drift terms.
%
%  Author: Jeff Borggaard, Virginia Tech
%
%  License: MIT
%
%  Version: 2.0.0
%
%  Part of the QQR library.
%%

  if ( nargin<3 ), S = []; end

  Q = asCell1(Q,'Q');
  R = asCell1(R,'R');
  S = asCell2(S);

  % manipulate state terms
  Q2 = zeros(n,n);
  for d=2:length(Q)
    if ( isempty(Q{d}) ), continue, end
    if ( d==2 && isequal(size(Q{d}),[n,n]) )
      Q{d} = reshape(Q{d},1,n^2);
    end
    validateattributes(Q{d},{'numeric'},{'size',[1,n^d]});
    Q{d} = full(double(Q{d}));
  end
  if ( length(Q)>=2 && ~isempty(Q{2}) )
    Q2 = reshape(Q{2},n,n);  Q2 = (Q2+Q2.')/2;
    Q{2} = reshape(Q2,1,n^2);
  end
  if ( ~isempty(Q) ), Q{1} = []; end

  % manipulate control terms
  if ( length(R)<2 || isempty(R{2}) )
    error('pqrNormalizeCost: the quadratic control cost R{2} is required')
  end
  for d=2:length(R)
    if ( isempty(R{d}) ), continue, end
    if ( d==2 && isequal(size(R{d}),[m,m]) )
      R{d} = reshape(R{d},1,m^2);
    end
    validateattributes(R{d},{'numeric'},{'size',[1,m^d]});
    R{d} = full(double(R{d}));
  end
  R2 = reshape(R{2},m,m);  R2 = (R2+R2.')/2;
  R{2} = reshape(R2,1,m^2);
  R{1} = [];
  [~,notPD] = chol(R2);
  if ( notPD )
    error('pqrNormalizeCost: the quadratic cost R{2} must be positive definite')
  end

  % manipulate cross-terms
  N = zeros(n,m);
  for a=1:size(S,1)
    for b=1:size(S,2)
      if ( isempty(S{a,b}) ), continue, end
      if ( a==1 && b==1 && isequal(size(S{a,b}),[n,m]) )
        % 2*x'*S*u = row*kron(x,u) with row(i,j) = 2*S(i,j), j fastest
        S{a,b} = 2*reshape(S{a,b}.',1,n*m);
      end
      validateattributes(S{a,b},{'numeric'},{'size',[1,n^a*m^b]});
      S{a,b} = full(double(S{a,b}));
    end
  end
  if ( ~isempty(S) && ~isempty(S{1,1}) )
    N = reshape(S{1,1},m,n).'/2;
  end

end % function pqrNormalizeCost


function [C] = asCell1(X,name)
%asCell1  [] / matrix / cell / struct (fields ending in the degree) to a 1D cell.
  if ( isempty(X) )
    C = {};
  elseif ( iscell(X) )
    C = X;
  elseif ( isstruct(X) )
    C = {};
    f = fieldnames(X);
    for i=1:length(f)
      tok = regexp(f{i},'(\d+)$','tokens','once');
      if ( isempty(tok) )
        error('pqrNormalizeCost: %s.%s does not end in a degree',name,f{i})
      end
      C{str2double(tok{1})} = X.(f{i});
    end
  elseif ( isnumeric(X) )
    C = {[], X};
  else
    error('pqrNormalizeCost: cannot interpret %s of class %s',name,class(X))
  end
end % function asCell1


function [C] = asCell2(X)
%asCell2  [] / matrix / cell / struct (fields S<a>_<b>) to a 2D cell.
%    This enables this software to be run in octave.
  if ( isempty(X) )
    C = {};
  elseif ( iscell(X) )
    C = X;
  elseif ( isstruct(X) )
    C = {};
    f = fieldnames(X);
    for i=1:length(f)
      tok = regexp(f{i},'(\d+)_(\d+)$','tokens','once');
      if ( isempty(tok) )
        error('pqrNormalizeCost: S.%s should be named S<a>_<b>',f{i})
      end
      C{str2double(tok{1}),str2double(tok{2})} = X.(f{i});
    end
  elseif ( isnumeric(X) )
    C = {X};
  else
    error('pqrNormalizeCost: cannot interpret S of class %s',class(X))
  end
end % function asCell2
