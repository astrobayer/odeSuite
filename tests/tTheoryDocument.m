classdef tTheoryDocument < matlab.unittest.TestCase
%TTHEORYDOCUMENT The theory document, checked without a LaTeX installation.
%   Class map (every test declares its class in its own H1 comment):
%     [CONTRACT]  the documented interface: what L10.4 requires to be there
%
%   WHY THIS EXISTS, AND IT IS NOT A STYLE CHECK. docs/src/theory.tex is
%   compiled by NOBODY. buildtool doc runs pdflatex only when pdflatex is
%   on PATH and prints SKIP otherwise, the authoring machine does not have
%   it, and the CI workflow installs no TeX. So the document can be broken
%   LaTeX - an unclosed environment, a \ref to a label that no longer
%   exists - and every gate stays green while the PDF fails to build for
%   whoever next tries (decision D-231).
%
%   This class checks what can be checked from the text alone: that the
%   environments balance, that every cross-reference resolves, that the
%   content L10.4 names is present, and that the two things L10.4 says
%   must NOT be in it are not. It is not a substitute for compiling, and
%   the record names installing TeX in CI as owed.
%
%   SYNTAX
%     results = runtests('tTheoryDocument')
%
%   INPUTS
%     (none) A test class takes no arguments.
%
%   OUTPUTS
%     (none) Results are reported through the MATLAB unit-test framework.
%
%   ERRORS
%     (none) This class raises no errors of its own.
%
%   ALGORITHM
%     The file is read as text and scanned with regular expressions. No
%     TeX is invoked and none is required.
%
%   EXAMPLE
%     runtests('tTheoryDocument')
%
%   See also TCONTENTS, TTOOLBOXMETADATA.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-18 15:00 UTC by Claude (Anthropic).

    methods (Static)
        function text = source()
            here = fileparts(mfilename('fullpath'));
            text = string(fileread(fullfile(fileparts(here), 'docs', ...
                'src', 'theory.tex')));
        end

        function body = stripComments(text)
            %STRIPCOMMENTS Drop TeX comments, keeping escaped \% intact.
            body = regexprep(text, '(?<!\\)%[^\n]*', '');
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tEveryEnvironmentIsClosed(tc)
            % [CONTRACT] \begin and \end balance, per environment name.
            %   An unclosed environment is the most common way a LaTeX
            %   document stops compiling, and the one a text edit is most
            %   likely to introduce.
            body = tTheoryDocument.stripComments(tTheoryDocument.source());
            opens = string(regexp(body, '\\begin\{([A-Za-z*]+)\}', ...
                'tokens'));
            closes = string(regexp(body, '\\end\{([A-Za-z*]+)\}', ...
                'tokens'));
            names = unique([opens(:); closes(:)]);
            for k = 1:numel(names)
                tc.verifyEqual(nnz(opens == names(k)), ...
                    nnz(closes == names(k)), sprintf( ...
                    'environment "%s": %d begin, %d end', names(k), ...
                    nnz(opens == names(k)), nnz(closes == names(k))));
            end
        end

        function tEveryReferenceResolves(tc)
            % [CONTRACT] Every \ref points at a \label that exists.
            %   An unresolved reference does not fail the build - it ships
            %   a document reading "??", which is how the missing second
            %   pdflatex pass hid for as long as it did.
            body = tTheoryDocument.stripComments(tTheoryDocument.source());
            refs = unique(string(regexp(body, ...
                '\\(?:eq)?ref\{([^}]+)\}', 'tokens')));
            labels = unique(string(regexp(body, '\\label\{([^}]+)\}', ...
                'tokens')));
            missing = setdiff(refs, labels);
            tc.verifyEmpty(missing, sprintf( ...
                'references with no label: %s', strjoin(missing, ', ')));
        end

        function tTheDocumentIsOnlyTheory(tc)
            % [CONTRACT] L10.4 says what must NOT be here, so assert that.
            %   v1.8 mixed a derivation, a 130-line changelog and a
            %   performance essay into one 45 kB file. The split put the
            %   changelog in CHANGELOG.md and the benchmarks in a
            %   GENERATED docs/benchmarks.md; this keeps them out.
            body = lower(tTheoryDocument.stripComments( ...
                tTheoryDocument.source()));
            tc.verifyFalse(contains(body, "\section{changelog"), ...
                'the changelog belongs in CHANGELOG.md');
            tc.verifyFalse(contains(body, "\section{benchmark"), ...
                'benchmarks belong in the generated docs/benchmarks.md');
            tc.verifyFalse(contains(body, "keep a changelog"), ...
                'no changelog content in the theory document');
        end

        function tEveryTopicL104NamesIsPresent(tc)
            % [CONTRACT] L10.4's thirteen topics, as fifteen markers.
            %   Thirteen topics, fifteen rows: the component's list folds
            %   the references and the interface into neighbouring items,
            %   and both are worth naming separately here.
            %
            %   A MARKER IS ONLY AS GOOD AS ITS SPECIFICITY, and the
            %   weakest ones are labels rather than words. "startup" or
            %   "variational" appear all over a document about an
            %   integrator, so their rows would survive the topic's
            %   removal and prove nothing; a \label{} is written once, for
            %   one section, and vanishes with it. Every row that CAN cite
            %   a label does, and the rows that cannot say what they are
            %   settling for. Three topics were absent when this was first
            %   written - stability, the known-limitations list and the
            %   gauge freedom in S - and were added in the same round
            %   (decision D-231).
            body = tTheoryDocument.stripComments(tTheoryDocument.source());
            topics = [ ...
                "second-order problem",     "doubly summed"
                "backward differences",     "backward difference"
                "exactness conditions",     "shift invariance"
                "gauge freedom in S",       "gauge"
                "exact rational values",    "Euler--Maclaurin"
                "local truncation error",   "Milne"
                "secular drift mechanism",  "930"
                "dense output derivation",  "sec:dense"
                "startup self-consistency", "not self-starting"
                "variational equations",    "\Phi_r'' = G_r \Phi_r"
                "stability and the ceiling", "sec:stability"
                "contraction estimate",     "rho(G_r)"
                "the dynamics interface",   "sec:interface"
                "known limitations",        "sec:limitations"
                "references",               "Berry"];
            for k = 1:size(topics, 1)
                tc.verifyTrue(contains(body, topics(k, 2)), sprintf( ...
                    ['L10.4 topic "%s" is not in docs/src/theory.tex ' ...
                    '(looked for "%s")'], topics(k, 1), topics(k, 2)));
            end
        end
    end
end
