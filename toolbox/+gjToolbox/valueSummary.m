function s = valueSummary(x)
%VALUESUMMARY Render a value compactly for a validator error message.
%   Produces a short, bounded-length description of any MATLAB value so that
%   validator messages can name the offending input without ever printing a
%   3000-element state vector into the command window. Called ONLY on the
%   error path, so its cost is irrelevant; the validators themselves allocate
%   nothing on the success path.
%
%   SYNTAX
%     s = gjToolbox.valueSummary(x)
%
%   INPUTS
%     x   any     [any]      The value that failed validation.
%
%   OUTPUTS
%     s   char    [1 x c]    Compact description, e.g. 'Inf', '0',
%                            '[3x1 double]', '"abc"', 'a struct 1x1'. Text,
%                            numbers and function handles are clipped to
%                            40, 24 and 48 characters; a class name is not
%                            clipped, so an object's summary is as long as
%                            its class name plus its size.
%
%   ERRORS
%     (none) This function never errors; it is used while constructing an
%     error message and must not be able to mask the real failure.
%
%   ALGORITHM
%     Scalars print by value, arrays print as size and class, everything else
%     prints as an article plus class name. Character data is quoted and
%     truncated.
%
%   EXAMPLE
%     gjToolbox.valueSummary(Inf)          % 'Inf'
%     gjToolbox.valueSummary(zeros(3,7))   % '[3x7 double]'
%
%   See also GJTOOLBOX.MUSTBESTEPSIZE, GJTOOLBOX.MUSTBEORDER.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-07-31 21:05 UTC by Claude Opus 5 (Anthropic).

try
    if (ischar(x) && isrow(x)) || (isstring(x) && isscalar(x))
        s = ['"' iTruncate(char(x), 40) '"'];
    elseif isempty(x)
        s = ['empty ' class(x) ' ' iSizeString(x)];
    elseif isscalar(x) && (isnumeric(x) || islogical(x))
        if isa(x, 'double')
            s = iTruncate(num2str(x, '%.6g'), 24);
        else
            s = [class(x) ' ' iTruncate(num2str(double(x), '%.6g'), 24)];
        end
    elseif isnumeric(x) || islogical(x)
        s = ['[' iSizeString(x) ' ' class(x) ']'];
    elseif isa(x, 'function_handle')
        s = iTruncate(func2str(x), 48);
    else
        s = ['a ' class(x) ' ' iSizeString(x)];
    end
catch
    s = 'a value that could not be displayed';
end
end

% -------------------------------------------------------------------------
function s = iSizeString(x)
%ISIZESTRING Size as '3x7'.
s = char(strjoin(string(size(x)), 'x'));
end

% -------------------------------------------------------------------------
function s = iTruncate(s, n)
%ITRUNCATE Clip a char row to N characters with an ellipsis.
if numel(s) > n
    s = [s(1:n-3) '...'];
end
end
