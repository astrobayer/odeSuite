classdef tOptionsEngine < matlab.unittest.TestCase
%TOPTIONSENGINE  Unit tests of the common options engine (optionsEngine.m).
%
%   DESCRIPTION
%     Carried word for word by every astrobayer toolbox, like the engine,
%     and therefore without a toolbox's version stamp. The tests use their
%     own schemas (local functions below) through the toolbox's front
%     function, which tests/optionsFront.m names, so they do not depend on
%     any toolbox's options. Change this file in ONE place and copy it.
%
%       results = runtests("tOptionsEngine")
%
%   COVERAGE
%     Defaults and derived defaults, the three call forms, dotted
%     sub-options, unknown names with a hint, former names, required
%     options, class / size / range / set / path checks, several classes
%     for one option, datetime values, a schema's own validator and
%     identifiers, every problem in one error, rules, presets, the stamp
%     (fast path, edited struct, wrong target, re-resolved defaults), the
%     resource level and promised paths, save and load, the canonical hash
%     against two Python references, the option table, and the engine
%     file's SHA-256 (no drift between toolboxes).
%
%   Created:  2026-12-17
%   Updated:  2026-12-17
%   Author:   Matthias Weigelt with support of Anthropic Claude
%             (Claude Fable 5.2, 2026-12-17)

    properties (Constant)
        % SHA-256 of optionsEngine.m, line ends normalised to LF, trailing
        % blank lines dropped. Changes ONLY together with the engine, in
        % every toolbox at once.
        EngineSha256 = "71336f3b5f64bc43a999b90fa797d942fa77f11beefbb964a7043f18a5f84492"
    end

    properties
        Fn       % the toolbox's options front
        Prefix   % its identifier prefix
        Engine   % its copy of optionsEngine.m
        Dir      % a temporary folder
    end

    methods (TestMethodSetup)
        function setUp(tc)
            front = optionsFront();
            tc.Fn = front.fn;
            tc.Prefix = front.prefix;
            tc.Engine = front.engine;
            fixture = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            tc.Dir = string(fixture.Folder);
        end
    end

    methods (Test)

        % ------------------------------------------------ completion

        function tDefaultsAreCompleteInSchemaOrder(tc)
            o = tc.Fn(iStage(), "WorkDir", tc.Dir);
            tc.verifyEqual(string(fieldnames(o))', ["WorkDir" "Satellite" "ArcLength_h" ...
                "Overlap_h" "AccProduct" "MaxPasses" "Weights" "FieldFile" "Verbose" ...
                "integrate" "meta"]);
            tc.verifyEqual(o.ArcLength_h, 30);
            tc.verifyEqual(o.AccProduct, "ACT1B");
            tc.verifyEqual(o.integrate.Order, 8);
            tc.verifyEqual(o.meta.target, "stage");
            tc.verifyEqual(o.meta.level, "static");
            tc.verifyEqual(o.meta.assumed, ["Satellite" "ArcLength_h" "Overlap_h" "AccProduct" ...
                "MaxPasses" "Weights" "FieldFile" "Verbose" "integrate.Step_s" "integrate.Order"]);
            tc.verifyEqual(strlength(o.meta.hash), 64);
        end

        function tTheThreeCallFormsAgree(tc)
            p = struct('WorkDir', tc.Dir, 'ArcLength_h', 24);
            a = tc.Fn(iStage(), p);
            b = tc.Fn(iStage(), "WorkDir", tc.Dir, "ArcLength_h", 24);
            c = tc.Fn(iStage(), struct('WorkDir', tc.Dir, 'ArcLength_h', 99), "ArcLength_h", 24);
            tc.verifyEqual(a, b);
            tc.verifyEqual(a, c, 'a name-value pair overrides the struct');
        end

        function tDerivedDefaultFollowsItsSource(tc)
            o = tc.Fn(iStage(), "WorkDir", tc.Dir, "Satellite", "D");
            tc.verifyEqual(o.AccProduct, "ACH1B");
        end

        function tDottedNameSetsASubOption(tc)
            o = tc.Fn(iStage(), "WorkDir", tc.Dir, "integrate.Order", 10);
            tc.verifyEqual(o.integrate.Order, 10);
            tc.verifyEqual(o.integrate.Step_s, 5);
            tc.verifyFalse(any(o.meta.assumed == "integrate.Order"));
        end

        function tSubOptionsAreStampedForTheirOwnTarget(tc)
            o = tc.Fn(iStage(), "WorkDir", tc.Dir);
            k = tc.Fn(iKernel(), o.integrate);
            tc.verifyEqual(k, o.integrate, 'the callee takes the forwarded struct as it is');
            tc.verifyEqual(k.meta.target, "kernel");
        end

        function tCharBecomesStringAndExactNumbersConvert(tc)
            o = tc.Fn(iStage(), "WorkDir", char(tc.Dir), "Satellite", 'D', "MaxPasses", int32(7));
            tc.verifyClass(o.WorkDir, 'string');
            tc.verifyEqual(o.Satellite, "D");
            tc.verifyClass(o.MaxPasses, 'double');
            tc.verifyEqual(o.MaxPasses, 7);
            o = tc.Fn(iStage(), "WorkDir", tc.Dir, "Verbose", 1);
            tc.verifyClass(o.Verbose, 'logical');
            tc.verifyTrue(o.Verbose);
        end

        function tPresetFillsBelowTheUser(tc)
            o = tc.Fn(iStage(), "WorkDir", tc.Dir, "Overlap_h", 2, "-preset", "short");
            tc.verifyEqual(o.ArcLength_h, 6, 'from the preset');
            tc.verifyEqual(o.Overlap_h, 2, 'the user over the preset');
            tc.verifyFalse(any(o.meta.assumed == "ArcLength_h"));
        end

        function tPresetFillsBelowAGivenSubOption(tc)
            % precedence is per option, also inside sub-options: a struct that gives one
            % sub-option keeps the preset's value for the other (1.1.1)
            o = tc.Fn(iStage(), struct("integrate", struct("Order", 10)), "WorkDir", tc.Dir, ...
                "-preset", "coarse");
            tc.verifyEqual(o.integrate.Order, 10, 'the struct over the preset');
            tc.verifyEqual(o.integrate.Step_s, 60, 'the preset where the struct says nothing');
            q = tc.Fn(iStage(), "WorkDir", tc.Dir, "integrate.Order", 10, "-preset", "coarse");
            tc.verifyEqual(rmfield(q.integrate, 'meta'), rmfield(o.integrate, 'meta'), ...
                'as with the dotted name');
            tc.verifyEqual(tc.Fn(iStage(), o).integrate, o.integrate, 'a completed struct is kept');
        end

        % --------------------------------------------------- refusals

        function tUnknownNameIsRefusedWithAHint(tc)
            ME = tc.caught(@() tc.Fn(iStage(), "WorkDir", tc.Dir, "ArcLenght_h", 24));
            tc.verifyEqual(string(ME.identifier), tc.Prefix + ":options:unknownName");
            tc.verifySubstring(ME.message, 'did you mean "ArcLength_h"?');
        end

        function tUnknownSubNameIsRefused(tc)
            ME = tc.caught(@() tc.Fn(iStage(), "WorkDir", tc.Dir, "integrate.Ordre", 8));
            tc.verifyEqual(string(ME.identifier), tc.Prefix + ":options:unknownName");
            tc.verifySubstring(ME.message, 'integrate.Ordre');
            ME = tc.caught(@() tc.Fn(iStage(), "WorkDir", tc.Dir, "Overlap_h.x", 8));
            tc.verifySubstring(ME.message, 'has no sub-options');
        end

        function tFormerNameIsAcceptedWithAWarning(tc)
            f = @() tc.Fn(iStage(), "WorkDir", tc.Dir, "ArcLength", 12);
            o = tc.verifyWarning(f, tc.Prefix + ":options:deprecatedName");
            tc.verifyEqual(o.ArcLength_h, 12);
            tc.verifyFalse(isfield(o, 'ArcLength'));
        end

        function tFormerAndNewNameTogetherAreRefused(tc)
            p = struct('WorkDir', tc.Dir, 'ArcLength', 12, 'ArcLength_h', 12);
            w = warning('off', char(tc.Prefix + ":options:deprecatedName"));
            restore = onCleanup(@() warning(w));
            ME = tc.caught(@() tc.Fn(iStage(), p));
            tc.verifyEqual(string(ME.identifier), tc.Prefix + ":options:duplicateName");
        end

        function tRequiredOptionMissing(tc)
            ME = tc.caught(@() tc.Fn(iStage()));
            tc.verifyEqual(string(ME.identifier), tc.Prefix + ":options:missing");
            tc.verifySubstring(ME.message, 'WorkDir');
        end

        function tValueChecks(tc)
            cases = {
                "Verbose", 2, "badType"
                "Verbose", "true", "badType"
                "ArcLength_h", "30", "badType"
                "MaxPasses", true, "badType"
                "ArcLength_h", [1 2], "badSize"
                "Weights", [1 2; 3 4], "badSize"
                "ArcLength_h", 0, "badRange"
                "Overlap_h", -1, "badRange"
                "MaxPasses", 2.5, "badRange"
                "ArcLength_h", NaN, "badRange"
                "Satellite", "E", "notAllowed"
                "integrate.Order", 7, "notAllowed"
                "WorkDir", "relative/folder", "path:notAbsolute"
                "FieldFile", "field.gfc", "path:notAbsolute"
                };
            for k = 1:size(cases, 1)
                args = {"WorkDir", tc.Dir, cases{k, 1}, cases{k, 2}};
                ME = tc.caught(@() tc.Fn(iStage(), args{:}));
                expected = tc.Prefix + ":options:" + cases{k, 3};
                if contains(cases{k, 3}, ":")
                    expected = tc.Prefix + ":" + cases{k, 3};
                end
                tc.verifyEqual(string(ME.identifier), expected, cases{k, 1} + " case " + k);
                tc.verifySubstring(ME.message, char(cases{k, 1}));
            end
            % 1.3.4: a complex value is refused as badType and named complex
            ME = tc.caught(@() tc.Fn(iStage(), "WorkDir", tc.Dir, "ArcLength_h", 1i));
            tc.verifyEqual(string(ME.identifier), tc.Prefix + ":options:badType");
            tc.verifySubstring(ME.message, 'got complex double');
        end

        function tAVectorTakesTheOrientationOfItsRow(tc)
            % 1.2.0: as MATLAB's arguments block does for (1,:), a column is turned into a
            % row, and so is an empty; a matrix stays refused (tValueChecks). Oracle: the
            % arguments block's rule.
            o = tc.Fn(iStage(), "WorkDir", tc.Dir, "Weights", [1; 2; 3]);
            tc.verifyEqual(o.Weights, [1 2 3]);
            o2 = tc.Fn(iStage(), "WorkDir", tc.Dir, "Weights", [1 2 3]);
            tc.verifyEqual(o2.meta.hash, o.meta.hash, "the turned value hashes as the row");
            S = iStage();
            S.fields(end + 1, :) = {"Tags", string.empty, "string", [1 NaN], "Tags", {}};
            o3 = tc.Fn(S, "WorkDir", tc.Dir);
            tc.verifyEqual(size(o3.Tags), [1 0], "an empty default is turned too");
        end

        function tAScalarIsExpandedToAFixedSize(tc)
            % 1.3.2: as an arguments block declared (1,2) expands a scalar, the engine
            % expands a scalar to a row's fixed size. Oracle: the arguments block's rule.
            S = iStage();
            S.fields(end + 1, :) = {"Stride", [1 1], "double", [1 2], "Stride", {}};
            o = tc.Fn(S, "WorkDir", tc.Dir, "Stride", 3);
            tc.verifyEqual(o.Stride, [3 3]);
        end

        function tAnUnknownNameOfATargetWithoutOptionsIsRefused(tc)
            % 1.3.3: a target with no option rows (a function whose names are all data)
            % refuses an unknown name as unknownName, not with MATLAB's comparison error.
            S.name = "empty";
            S.fields = cell(0, 6);
            tc.verifyError(@() tc.Fn(S, "Nope", 1), tc.Prefix + ":options:unknownName");
            o = tc.Fn(S);
            tc.verifyEmpty(setdiff(string(fieldnames(o)), "meta"));
        end

        function tAnyShapeAdmitsAnNDArray(tc)
            % 1.2.0: a row of size [NaN NaN] admits any size, an N-D array included, as an
            % arguments block without a size does. Oracle: the arguments block's rule.
            S = iStage();
            S.fields(end + 1, :) = {"Stack", [], "double", [NaN NaN], "Pages", ...
                {"AllowEmpty", true}};
            o = tc.Fn(S, "WorkDir", tc.Dir, "Stack", zeros(3, 3, 5));
            tc.verifyEqual(size(o.Stack), [3 3 5]);
        end

        function tANameAndItsFormerNameAsPairsAreRefused(tc)
            % 1.3.1: an option given as a pair under its name and under a former name
            % is refused, as inside a struct; one name twice stays allowed, the last
            % wins (MATLAB's rule for repeated name-value arguments).
            warning("off", tc.Prefix + ":options:deprecatedName");
            tc.addTeardown(@() warning("on", tc.Prefix + ":options:deprecatedName"));
            ME = tc.caught(@() tc.Fn(iStage(), "WorkDir", tc.Dir, "ArcLength_h", 10, ...
                "ArcLength", 10));
            tc.verifyEqual(string(ME.identifier), tc.Prefix + ":options:duplicateName");
            o = tc.Fn(iStage(), "WorkDir", tc.Dir, "ArcLength_h", 10, "ArcLength_h", 12);
            tc.verifyEqual(o.ArcLength_h, 12);
        end

        function tAnEmptyDoubleIsTheEmptyOfTheClass(tc)
            % 1.3.0: [] for a non-numeric row is that class's empty, as an arguments
            % block converts it (string [] is a 0x0 string). Oracle: the arguments
            % block's conversion; a non-empty double stays refused (badType).
            S = iStage();
            S.fields(end + 1, :) = {"Window", datetime.empty, ["datetime" "string"], ...
                [NaN NaN], "Days", {"AllowEmpty", true}};
            S.fields(end + 1, :) = {"Label", string.empty, "string", [NaN NaN], "Label", ...
                {"AllowEmpty", true}};
            o = tc.Fn(S, "WorkDir", tc.Dir, "Window", [], "Label", []);
            tc.verifyClass(o.Window, "datetime");
            tc.verifyEmpty(o.Window);
            tc.verifyClass(o.Label, "string");
            tc.verifyEmpty(o.Label);
            ME = tc.caught(@() tc.Fn(S, "WorkDir", tc.Dir, "Label", 5));
            tc.verifyEqual(string(ME.identifier), tc.Prefix + ":options:badType");
        end

        function tEmptyIsAllowedOnlyWhereTheSchemaSaysSo(tc)
            o = tc.Fn(iStage(), "WorkDir", tc.Dir, "FieldFile", "");
            tc.verifyEqual(o.FieldFile, "");
            ME = tc.caught(@() tc.Fn(iStage(), "WorkDir", tc.Dir, "Satellite", ""));
            tc.verifyEqual(string(ME.identifier), tc.Prefix + ":options:notAllowed");
        end

        function tEveryProblemIsReportedInOneError(tc)
            ME = tc.caught(@() tc.Fn(iStage(), "Satellite", "E", "ArcLength_h", -1, ...
                "Nonsense", 1, "integrate.Order", 7));
            kinds = string(cellfun(@(c) c.identifier, ME.cause, 'UniformOutput', false))';
            tc.verifyEqual(sort(extractAfter(kinds, tc.Prefix + ":options:")), ...
                sort(["unknownName" "missing" "notAllowed" "badRange" "notAllowed"]));
            tc.verifySubstring(ME.message, '5 problems');
        end

        function tRulesAreChecked(tc)
            ME = tc.caught(@() tc.Fn(iStage(), "WorkDir", tc.Dir, "Overlap_h", 40));
            tc.verifyEqual(string(ME.identifier), tc.Prefix + ":options:rule");
            tc.verifySubstring(ME.message, 'overlapBelowArc');
            ME = tc.caught(@() tc.Fn(iStage(), "WorkDir", tc.Dir, "Satellite", "D", ...
                "AccProduct", "ACT1B"));
            tc.verifySubstring(ME.message, 'accProductOfSatellite');
        end

        function tUnknownPresetTargetAndFlag(tc)
            ME = tc.caught(@() tc.Fn(iStage(), "WorkDir", tc.Dir, "-preset", "shrt"));
            tc.verifyEqual(string(ME.identifier), tc.Prefix + ":options:unknownPreset");
            tc.verifySubstring(ME.message, 'did you mean "short"?');
            ME = tc.caught(@() tc.Fn("noSuchTarget"));
            tc.verifyEqual(string(ME.identifier), tc.Prefix + ":options:unknownTarget");
            ME = tc.caught(@() tc.Fn(iStage(), "-nonsense", 1));
            tc.verifyEqual(string(ME.identifier), tc.Prefix + ":options:badCall");
            ME = tc.caught(@() tc.Fn(iStage(), "WorkDir"));
            tc.verifyEqual(string(ME.identifier), tc.Prefix + ":options:badCall");
        end

        function tBadSchemaIsRefused(tc)
            S = iKernel();
            S.fields{1, 3} = "complex";
            ME = tc.caught(@() tc.Fn(S));
            tc.verifyEqual(string(ME.identifier), tc.Prefix + ":options:badSchema");
            S = iKernel();
            S.fields{2, 1} = "meta";
            ME = tc.caught(@() tc.Fn(S));
            tc.verifyEqual(string(ME.identifier), tc.Prefix + ":options:badSchema");
        end

        function tSeveralClassesAndASchemasOwnValidator(tc)
            o = tc.Fn(iSpan());
            tc.verifyEqual(o.Range, []);
            o = tc.Fn(iSpan(), "Range", [58849 58850]);
            tc.verifyClass(o.Range, 'double');
            d = datetime(2020, 1, 1) + days([0 1]);
            o = tc.Fn(iSpan(), "Range", d);
            tc.verifyEqual(o.Range, d);
            ME = tc.caught(@() tc.Fn(iSpan(), "Range", "2020-01-01"));
            tc.verifyEqual(string(ME.identifier), tc.Prefix + ":options:badType");
            tc.verifySubstring(ME.message, 'double or datetime');
            ME = tc.caught(@() tc.Fn(iSpan(), "Range", [1 2 3]));
            tc.verifyEqual(string(ME.identifier), tc.Prefix + ":span:badRange", ...
                'the identifier the schema names');
            tc.verifySubstring(ME.message, 'two epochs');
            ME = tc.caught(@() tc.Fn(iSpan(), "Count", 3));
            tc.verifyEqual(string(ME.identifier), tc.Prefix + ":options:badValue");
            ME = tc.caught(@() tc.Fn(iSpan(), "Count", 4, "Range", d));
            tc.verifyEqual(string(ME.identifier), tc.Prefix + ":span:evenWithRange", ...
                'a rule with its own identifier');
        end

        function tDatetimeIsHashedSavedAndLoaded(tc)
            % Canonical text, SHA-256 by Python's hashlib on 2026-12-17:
            % {"T":{"d":[1,2],"v":["2020-01-01T00:00:00.000000000",
            %  "2020-01-02T12:00:00.500000000"],"z":""}}
            S.name = "epochs";
            S.fields = {"T", NaT(1, 0), "datetime", [1 NaN], "epochs", {}};
            t = [datetime(2020, 1, 1), datetime(2020, 1, 2, 12, 0, 0.5)];
            o = tc.Fn(S, "T", t);
            tc.verifyEqual(o.meta.hash, ...
                "385ffe7fe269f1556fe67f84a3075a885b93b086e1edef6c321b2db675b11851");
            file = fullfile(tc.Dir, "epochs.json");
            for value = {t, [t(1) NaT], NaT(1, 0), datetime(2020, 1, 1, 'TimeZone', 'UTC')}
                o = tc.Fn(S, "T", value{1}, "-save", file);
                p = tc.Fn(S, "-load", file);
                tc.verifyEqual(p.T, o.T);
                tc.verifyEqual(string(p.T.TimeZone), string(o.T.TimeZone));
                tc.verifyEqual(p.meta.hash, o.meta.hash);
            end
        end

        % ------------------------------------------------------ stamp

        function tCompletionIsIdempotent(tc)
            o = tc.Fn(iStage(), "WorkDir", tc.Dir, "Satellite", "D");
            tc.verifyEqual(tc.Fn(iStage(), o), o);
        end

        function tAnEditedStructIsCheckedAgain(tc)
            o = tc.Fn(iStage(), "WorkDir", tc.Dir);
            o.ArcLength_h = -5;
            ME = tc.caught(@() tc.Fn(iStage(), o));
            tc.verifyEqual(string(ME.identifier), tc.Prefix + ":options:badRange");
            o.ArcLength_h = 12;
            p = tc.Fn(iStage(), o);
            tc.verifyEqual(p.ArcLength_h, 12);
            tc.verifyNotEqual(p.meta.hash, o.meta.hash);
        end

        function tAnEditThatBreaksARuleIsCaught(tc)
            o = tc.Fn(iStage(), "WorkDir", tc.Dir);
            o.Satellite = "D";
            ME = tc.caught(@() tc.Fn(iStage(), o));
            tc.verifyEqual(string(ME.identifier), tc.Prefix + ":options:rule");
        end

        function tDefaultsAreResolvedAgainUnderAnOverride(tc)
            o = tc.Fn(iStage(), "WorkDir", tc.Dir);
            p = tc.Fn(iStage(), o, "Satellite", "D");
            tc.verifyEqual(p.AccProduct, "ACH1B", 'the derived default follows the override');
            q = tc.Fn(iStage(), "WorkDir", tc.Dir, "AccProduct", "ACT1B");
            ME = tc.caught(@() tc.Fn(iStage(), q, "Satellite", "D"));
            tc.verifyEqual(string(ME.identifier), tc.Prefix + ":options:rule", ...
                'a value the user chose is kept, so the rule fires');
        end

        function tAStructOfAnotherTargetIsRefused(tc)
            k = tc.Fn(iKernel());
            ME = tc.caught(@() tc.Fn(iVector(), k));
            tc.verifyEqual(string(ME.identifier), tc.Prefix + ":options:wrongTarget");
        end

        function tTheHashIsThePythonReference(tc)
            % Canonical text (sorted keys, array form, %.17g), SHA-256 by
            % Python's hashlib on 2026-12-17:
            % {"A":1.5,"B":"x","E":{"s":[1,0],"v":[]},"L":true,"N":"NaN",
            %  "V":{"s":[1,3],"v":[1,2,3]},"Zeta":-0.25,"alpha":"a\\b\"c"}
            o = tc.Fn(iVector());
            tc.verifyEqual(o.meta.hash, ...
                "97b891f6a639c6bbf84b5fef6f9c11ce04c8f575a53278623d8e86a7d9fa8a64");
        end

        function tTheHashSeesEveryValue(tc)
            a = tc.Fn(iVector());
            b = tc.Fn(iVector(), "V", [1 2 3 + eps(3)]);
            c = tc.Fn(iVector(), "V", [1 2 3]);
            tc.verifyNotEqual(a.meta.hash, b.meta.hash);
            tc.verifyEqual(a.meta.hash, c.meta.hash, 'given or assumed, the content is the same');
        end

        % -------------------------------------------------- resources

        function tResourceLevel(tc)
            file = fullfile(tc.Dir, "field.gfc");
            args = {"WorkDir", tc.Dir, "FieldFile", file};
            o = tc.Fn(iStage(), args{:});
            tc.verifyEqual(o.meta.level, "static", 'the static level does not look at the disk');
            ME = tc.caught(@() tc.Fn(iStage(), args{:}, "-check", "resources"));
            tc.verifyEqual(string(ME.identifier), tc.Prefix + ":options:missingResource");
            ME = tc.caught(@() tc.Fn(iStage(), o, "-check", "resources"));
            tc.verifyEqual(string(ME.identifier), tc.Prefix + ":options:missingResource", ...
                'a struct stamped "static" is checked again at the higher level');
            p = tc.Fn(iStage(), args{:}, "-check", "resources", "-promised", file);
            tc.verifyEqual(p.meta.level, "resources");
            p = tc.Fn(iStage(), args{:}, "-check", "resources", "-promised", tc.Dir);
            tc.verifyEqual(p.meta.level, "resources", 'below a promised folder');
            fid = fopen(file, 'w'); fclose(fid);
            p = tc.Fn(iStage(), args{:}, "-check", "resources");
            tc.verifyEqual(tc.Fn(iStage(), p), p, 'a "resources" stamp passes a "static" call');
        end

        function tOutputFolderNeedsItsParent(tc)
            o = tc.Fn(iStage(), "WorkDir", fullfile(tc.Dir, "new"), "-check", "resources");
            tc.verifyEqual(o.meta.level, "resources");
            ME = tc.caught(@() tc.Fn(iStage(), "WorkDir", fullfile(tc.Dir, "a", "b"), ...
                "-check", "resources"));
            tc.verifyEqual(string(ME.identifier), tc.Prefix + ":options:missingResource");
        end

        % ---------------------------------------------- save and load

        function tSaveAndLoadRoundTrip(tc)
            file = fullfile(tc.Dir, "stage.json");
            o = tc.Fn(iStage(), "WorkDir", tc.Dir, "Satellite", "D", "Weights", [1 0.1 1/3], ...
                "-save", file);
            p = tc.Fn(iStage(), "-load", file);
            tc.verifyEqual(iBare(p), iBare(o));
            tc.verifyEqual(p.meta.hash, o.meta.hash);
            tc.verifyEmpty(p.meta.assumed(~startsWith(p.meta.assumed, "integrate.")), ...
                'a loaded file reproduces its values; none is a default again');
            file = fullfile(tc.Dir, "vector.json");
            o = tc.Fn(iVector(), "-save", file);
            p = tc.Fn(iVector(), "-load", file);
            tc.verifyEqual(iBare(p), iBare(o));
            tc.verifyTrue(isnan(p.N));
            tc.verifyClass(p.E, 'string');
            tc.verifySize(p.E, [1 0]);
            text = string(fileread(file));
            tc.verifySubstring(text, '"target":"vector"');
            tc.verifySubstring(text, char(o.meta.hash));
        end

        function tLoadRefusesAnotherTargetAndAMissingFile(tc)
            file = fullfile(tc.Dir, "kernel.json");
            tc.Fn(iKernel(), "-save", file);
            ME = tc.caught(@() tc.Fn(iVector(), "-load", file));
            tc.verifyEqual(string(ME.identifier), tc.Prefix + ":options:wrongTarget");
            ME = tc.caught(@() tc.Fn(iVector(), "-load", fullfile(tc.Dir, "none.json")));
            tc.verifyEqual(string(ME.identifier), tc.Prefix + ":options:cannotRead");
            ME = tc.caught(@() tc.Fn(iKernel(), struct('Order', 8), "-load", file));
            tc.verifyEqual(string(ME.identifier), tc.Prefix + ":options:badCall");
        end

        function tALoadedFileIsCheckedLikeAnyInput(tc)
            file = fullfile(tc.Dir, "kernel.json");
            tc.Fn(iKernel(), "-save", file);
            text = replace(string(fileread(file)), '"Order":8', '"Order":7');
            fid = fopen(file, 'w'); fwrite(fid, char(text)); fclose(fid);
            ME = tc.caught(@() tc.Fn(iKernel(), "-load", file));
            tc.verifyEqual(string(ME.identifier), tc.Prefix + ":options:notAllowed");
        end

        % -------------------------------------------------- the rest

        function tTheOptionTable(tc)
            T = tc.Fn(iStage(), "-doc");
            tc.verifyClass(T, 'table');
            tc.verifyEqual(T.Name', ["WorkDir" "Satellite" "ArcLength_h" "Overlap_h" ...
                "AccProduct" "MaxPasses" "Weights" "FieldFile" "Verbose" "integrate" ...
                "integrate.Step_s" "integrate.Order"]);
            tc.verifyEqual(T.Default(T.Name == "WorkDir"), "(required)");
            tc.verifyEqual(T.Default(T.Name == "AccProduct"), "(derived)");
            tc.verifyEqual(T.Default(T.Name == "ArcLength_h"), "30");
            tc.verifyEqual(T.Size(T.Name == "Weights"), "1x:");
            tc.verifyTrue(all(strlength(T.Description) > 0));
        end

        function tTheTargetsAreListed(tc)
            targets = tc.Fn();
            tc.verifyClass(targets, 'string');
            tc.verifyTrue(isrow(targets) && ~isempty(targets));
        end

        function tTheEngineIsTheCommonOne(tc)
            % No drift: the toolbox's copy of the engine has the pinned SHA-256.
            lines = string(splitlines(fileread(tc.Engine)));
            while ~isempty(lines) && strlength(strtrim(lines(end))) == 0
                lines(end) = [];
            end
            bytes = unicode2native(char(strjoin(lines, newline) + newline), 'UTF-8');
            md = java.security.MessageDigest.getInstance('SHA-256');
            md.update(typecast(bytes(:), 'int8'));
            tc.verifyEqual(string(sprintf('%02x', typecast(md.digest(), 'uint8'))), ...
                tc.EngineSha256, "optionsEngine.m differs from the common engine; copy it " + ...
                "from the canonical source, never edit a copy");
        end

    end

    methods
        function ME = caught(tc, f)
            % The exception F throws; the test fails when it throws none.
            ME = MException('tOptionsEngine:none', 'nothing was thrown');
            try
                f();
            catch ME
            end
            tc.assertNotEqual(string(ME.identifier), "tOptionsEngine:none", 'no error was thrown');
        end
    end
end

% ----------------------------------------------------------- test schemas

function S = iStage()
% A stage with every schema element.
S.name = "stage";
S.fields = {
    "WorkDir",     "",    "string",  [1 1],   "Folder the stage writes to", ...
        {"Required", true, "Kind", "outputDir"}
    "Satellite",   "C",   "string",  [1 1],   "Satellite", {"Allowed", ["C" "D"]}
    "ArcLength_h", 30,    "double",  [1 1],   "Arc length", ...
        {"Min", 0, "MinExclusive", true, "Aliases", "ArcLength", "DeprecatedSince", "2.0.0"}
    "Overlap_h",   3,     "double",  [1 1],   "Overlap", {"Min", 0}
    "AccProduct",  "",    "string",  [1 1],   "Accelerometer product", ...
        {"Derive", @(o) iAccProduct(o.Satellite), "Allowed", ["ACT1B" "ACH1B"]}
    "MaxPasses",   20,    "double",  [1 1],   "Passes", {"Min", 1, "Integer", true}
    "Weights",     [1 1 1], "double", [1 NaN], "Weight per axis", {"Min", 0}
    "FieldFile",   "",    "string",  [1 1],   "Monthly field", ...
        {"Kind", "inputFile", "AllowEmpty", true}
    "Verbose",     false, "logical", [1 1],   "Progress lines", {}
    "integrate",   [],    "struct",  [1 1],   "Integration", {"Sub", iKernel()}
    };
S.rules = {
    "overlapBelowArc", "Overlap_h must be smaller than ArcLength_h", ...
        @(o) o.Overlap_h < o.ArcLength_h
    "accProductOfSatellite", "AccProduct must be ACT1B for C and ACH1B for D", ...
        @(o) o.AccProduct == iAccProduct(o.Satellite)
    };
S.presets.short = struct('ArcLength_h', 6, 'Overlap_h', 1);
S.presets.coarse = struct('integrate', struct('Step_s', 60, 'Order', 4));
end

function S = iKernel()
% The callee's options.
S.name = "kernel";
S.fields = {
    "Step_s", 5, "double", [1 1], "Step", {"Min", 0, "MinExclusive", true}
    "Order",  8, "double", [1 1], "Order", {"Allowed", [4 6 8 10 12]}
    };
end

function S = iSpan()
% Two classes for one option, a validator with its own identifier, a rule with one.
S.name = "span";
S.fields = {
    "Range", [], ["double" "datetime"], [NaN NaN], "two epochs, or empty", ...
        {"AllowEmpty", true, "Validate", @iTwoEpochs, "ValidateId", "span:badRange"}
    "Count", 2, "double", [1 1], "an even count", ...
        {"Validate", @(v) iIf(mod(v, 2) ~= 0, "must be even")}
    };
S.rules = {
    "span:evenWithRange", "Count must be 2 when Range is given", ...
        @(o) isempty(o.Range) || o.Count == 2
    };
end

function why = iTwoEpochs(v)
% "" for two epochs.
why = iIf(numel(v) ~= 2, "must be two epochs");
end

function text = iIf(condition, text)
% TEXT when the condition holds, "" otherwise.
if ~condition
    text = "";
end
end

function S = iVector()
% The values of the cross-language hash vector.
S.name = "vector";
S.fields = {
    "A",     1.5,           "double",  [1 1],   "a number", {}
    "B",     "x",           "string",  [1 1],   "a text", {}
    "V",     [1 2 3],       "double",  [1 NaN], "a row", {}
    "L",     true,          "logical", [1 1],   "a switch", {}
    "N",     NaN,           "double",  [1 1],   "not a number", {"AllowNaN", true}
    "E",     strings(1, 0), "string",  [1 NaN], "an empty row", {}
    "Zeta",  -0.25,         "double",  [1 1],   "sorts before alpha", {}
    "alpha", "a\b""c",      "string",  [1 1],   "needs escaping", {}
    };
end

function o = iBare(o)
% The options without their stamps, at every level.
o = rmfield(o, 'meta');
for name = string(fieldnames(o))'
    if isstruct(o.(name)) && isfield(o.(name), 'meta')
        o.(name) = iBare(o.(name));
    end
end
end

function p = iAccProduct(satellite)
% ACT1B for C, ACH1B for D.
if satellite == "D"
    p = "ACH1B";
else
    p = "ACT1B";
end
end
