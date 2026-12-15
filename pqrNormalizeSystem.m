function [A,B,Nxx,Nxu,Nuu] = pqrNormalizeSystem(E,A,B,Nxx,Nxu,Nuu)
%pqrNormalizeSystem Validates a descriptor PQR system and puts it in ODE form.
%
%  The descriptor (generalized) polynomial system
%
%     E\dot{x} = A*x + B*u + sum_d Nxx{d}*kron(x^(d))
%                          + sum_d Nxu{d}*kron(x^(d),u)
%                          + sum_d Nuu{d}*kron(u^(d))
%
%  is multiplied through by inv(E) once, so that the rest of the PQR code
%  only works with an explicit (E = I) system.  Here x^(d) is shorthand for
%  kron(x,kron(x,...,x)) with d copies of x.
%
%  Usage:  [A,B,Nxx,Nxu,Nuu] = pqrNormalizeSystem(E,A,B,Nxx,Nxu,Nuu);
%
%  Inputs:
%     E    the mass matrix of size [n,n], or [] for the identity
%     A    system matrix of size [n,n]
%     B    control input matrix of size [n,m]
%     Nxx  polynomial state terms: a cell array with Nxx{d} of size [n,n^d],
%          d>=2 (Nxx{1} is ignored), a single [n,n^2] matrix (taken as
%          Nxx{2}), or [] if absent
%     Nxu  state-control terms: a cell array with Nxu{d} of size [n,n^d*m]
%          multiplying kron(x^(d),u), d>=1, a single [n,n*m] matrix (taken as
%          Nxu{1}), or [] if absent
%     Nuu  polynomial control terms: a cell array with Nuu{d} of size [n,m^d],
%          d>=2 (Nuu{1} is ignored), a single [n,m^2] matrix (taken as
%          Nuu{2}), or [] if absent
%
%  Outputs:
%     A,B,Nxx,Nxu,Nuu  the corresponding terms of the explicit system
%                      (cell arrays, with empty entries for absent terms)
%
%  A singular or nearly singular E raises an error.  For a DAE, project the
%  system onto its differential subspace first.
%
%  To Do: exploit sparsity in E and address the DAE case.
%
%  Author: Jeff Borggaard, Virginia Tech
%
%  License: MIT
%
%  Version: 2.0.0
%
%  Part of the QQR library.
%%

  n = size(A,1);
  m = size(B,2);

  classes = {'numeric'};
  validateattributes(A,classes,{'size',[n,n]});
  validateattributes(B,classes,{'size',[n,m]});

  Nxx = asCell(Nxx,2);
  Nxu = asCell(Nxu,1);
  Nuu = asCell(Nuu,2);

  for d=2:length(Nxx)
    if ( ~isempty(Nxx{d}) )
      validateattributes(Nxx{d},classes,{'size',[n,n^d]});
    end
  end
  for d=1:length(Nxu)
    if ( ~isempty(Nxu{d}) )
      validateattributes(Nxu{d},classes,{'size',[n,n^d*m]});
    end
  end
  for d=2:length(Nuu)
    if ( ~isempty(Nuu{d}) )
      validateattributes(Nuu{d},classes,{'size',[n,m^d]});
    end
  end
  if ( ~isempty(Nxx) ), Nxx{1} = []; end   % Nxx{1} and Nuu{1} are ignored
  if ( ~isempty(Nuu) ), Nuu{1} = []; end

  A = full(double(A));
  B = full(double(B));

  if ( isempty(E) )
    return
  end

  validateattributes(E,classes,{'size',[n,n]});
  condE = cond(full(E));
  if ( ~isfinite(condE) || condE>1e12 )
    error(['pqrNormalizeSystem: E is singular or nearly singular ',...
           '(cond = %.3g).  An invertible mass matrix is required; for a ',...
           'DAE, project onto the differential subspace first.'],condE);
  end

  [L,U,P] = lu(E);
  Einv = @(M) U\(L\(P*M));
  A = Einv(A);
  B = Einv(B);
  Nxx = applyToCell(Einv,Nxx);
  Nxu = applyToCell(Einv,Nxu);
  Nuu = applyToCell(Einv,Nuu);

end % function pqrNormalizeSystem


function [C] = asCell(N,defaultIndex)
%asCell  Accepts [], a single matrix, or a cell array of coefficients.
  if ( isempty(N) )
    C = {};
  elseif ( iscell(N) )
    C = N;
    for d=1:length(C)
      if ( ~isempty(C{d}) ), C{d} = full(double(C{d})); end
    end
  elseif ( isnumeric(N) )
    C = cell(1,defaultIndex);
    C{defaultIndex} = full(double(N));
  else
    error('pqrNormalizeSystem: cannot interpret an input of class %s',class(N))
  end
end % function asCell


function [C] = applyToCell(f,C)
  for d=1:length(C)
    if ( ~isempty(C{d}) ), C{d} = f(C{d}); end
  end
end % function applyToCell
