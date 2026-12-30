function varargout = run_demo(varargin)
% Display an RGB recovery or return the requested outputs without printing arrays.
if ~isempty(varargin)
    varargin = [{'b'},varargin];
end
if nargout == 0
    demo_image(varargin{:});
else
    [varargout{1:nargout}] = demo_image(varargin{:});
end
end
