function [value,gradient] = Laplace_fun(x,e,choice)
% Evaluate the surrogate and its right derivative with respect to |x|.
if nargin < 3, choice = 'b'; end
assert(isscalar(e) && e > 0,'Positive scale required.');
r = abs(x);
switch lower(char(choice))
    case {'b','rational'}
        value = r./(e+r);
        if nargout > 1, gradient = e./(e+r).^2; end
    case {'a','exponential'}
        decay = exp(-r./e);
        value = 1-decay;
        if nargout > 1, gradient = decay./e; end
    case {'c','atan','arctan'}
        value = (2/pi)*atan(r./e);
        if nargout > 1, gradient = (2*e)./(pi*(e^2+r.^2)); end
    otherwise
        error('Choose b (rational), a (exponential) or c (arctan).');
end
end
