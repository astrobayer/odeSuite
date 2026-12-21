function logbook(msg, fileID, showOnScreen)
%LOGBOOK Show a message on screen and write it to a file: the one way a toolbox prints.
%
%   THE COMMON MESSAGING FUNCTION OF THE ASTROBAYER TOOLBOXES. This file is
%   carried word for word by every toolbox (in +<toolbox>/+internal); the
%   carried test tOptionsConformance pins its SHA-256. Change it in ONE place
%   (ci-admin options/) and copy it; never edit a copy. The rule it serves is
%   R8 of ci-admin docs/OPTIONS_STANDARD.md.
%
%   SYNTAX
%     <toolbox>.internal.logbook(msg)
%     <toolbox>.internal.logbook(msg, fileID)
%     <toolbox>.internal.logbook(msg, fileID, showOnScreen)
%
%   DESCRIPTION
%     Every message a function of an astrobayer toolbox prints goes through
%     this function (rule R8). The function takes the options FileID and
%     ShowOnScreen through the options engine and hands them on:
%
%       <toolbox>.internal.logbook(sprintf("read %d files\n", n), ...
%           options.FileID, options.ShowOnScreen);
%
%     The message is written as it is, never read as a format: a % or a
%     backslash in it (a path, a percentage) prints as itself. Build it with
%     sprintf, including the line end. Writing data to a file (a table, a
%     report) is not a message and stays the function's own fprintf.
%
%   INPUTS
%     msg           (1,:) char or (1,1) string   the text, line ends included
%     fileID        (1,1) double   file identifier from fopen; -1 (default)
%                                  writes no file. 1 is the screen, so
%                                  fileID 1 with showOnScreen true prints
%                                  the message twice.
%     showOnScreen  (1,1) logical  print on screen (default true)
%
%   OUTPUTS
%     none
%
%   ACCURACY
%     Not applicable: text is written unchanged.
%
%   ERRORS
%     MATLAB:validators:*  from the arguments block: msg is no text, fileID
%                          is no integer scalar, showOnScreen no logical
%                          scalar. A fileID that is no open file is fprintf's
%                          error (MATLAB:FileIO:InvalidFid).
%
%   EXAMPLE
%     % in a function of the toolbox <toolbox>, with its options at hand:
%     %   <toolbox>.internal.logbook(sprintf("%d %% done\n", 50));   % 50 % done
%     %   f = fopen(tempname, "w");
%     %   <toolbox>.internal.logbook(sprintf("C:\\data\n"), f, false);   % file only
%     %   fclose(f);
%
%   LIMITATIONS
%     Text only: a table or an object is turned into text by the caller
%     (formattedDisplayText). The file is neither opened nor closed here.
%
%   See also fprintf, sprintf, formattedDisplayText

%   Author:    Matthias Weigelt. Created 12.02.2025.
%   License:   the LICENSE file of the repository that carries this copy.
%   1.0.0 (2026-12-21, Claude Opus 5.5, Anthropic): the common copy of the
%             owner's logbook (12.02.2025) for every astrobayer toolbox; the
%             message is printed with "%s", not used as the format; fileID is
%             an integer; help in the toolboxes' template.

arguments
    msg {mustBeTextScalar}
    fileID (1,1) double {mustBeInteger} = -1
    showOnScreen (1,1) logical = true
end

if fileID >= 0, fprintf(fileID, '%s', msg); end
if showOnScreen, fprintf('%s', msg); end
end
