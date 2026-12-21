function registry = optionsSchemas()
%OPTIONSSCHEMAS  The options targets of the toolbox and the schema of each.
%
%   registry = optionsSchemas()
%
%   The ONE authority for the options of the functions of gjToolbox: name,
%   default, class, size, range and admitted values (options standard R3). Read
%   by gjToolbox.optionSet through the common options engine. A target has the
%   name of its function (a class method: Class_method). The rows were
%   generated from the arguments blocks of main by convertToEngine.py, so they
%   state what the blocks stated; a validator the engine does not state itself
%   is run as it is (iRunValidators).
%
%   SYNTAX
%     registry = optionsSchemas()
%
%   INPUTS
%     (none)
%
%   OUTPUTS
%     registry  struct  [1 x 1]  One field per target, each a function_handle
%                                returning the target's schema: .name, .version,
%                                .fields [n x 6] cell {Name, Default, Class,
%                                Size, Description, Extras}, .rules [m x 3] cell.
%
%   ERRORS
%     none; the engine checks a schema when it reads it
%     (gjToolbox:options:badSchema)
%
%   ALGORITHM
%     A table of rows; nothing is computed here but derived defaults,
%     which the engine evaluates.
%
%   EXAMPLE
%     r = optionsSchemas(); S = r.("Options")();   % from gjToolbox.optionSet
%
%   See also gjToolbox.optionSet.
%
%   Generated 2026-12-18 20:43 UTC by Claude Opus 5.5 (Anthropic); convertToEngine.py.
registry = struct();
    registry.Options = @iTarget_Options;
    registry.Dynamics = @iTarget_Dynamics;
    registry.FunctionHandleSource = @iTarget_FunctionHandleSource;
    registry.Grid_fromSpan = @iTarget_Grid_fromSpan;
    registry.Grid_fromSeconds = @iTarget_Grid_fromSeconds;
    registry.Grid_fromUTC = @iTarget_Grid_fromUTC;
    registry.Grid_fromMjd = @iTarget_Grid_fromMjd;
    registry.Grid = @iTarget_Grid;
    registry.altIrkGauss = @iTarget_altIrkGauss;
    registry.altMcpi = @iTarget_altMcpi;
    registry.coeffGenerate = @iTarget_coeffGenerate;
    registry.coeffVerify = @iTarget_coeffVerify;
    registry.compare = @iTarget_compare;
    registry.modelEncke = @iTarget_modelEncke;
    registry.modelVariational = @iTarget_modelVariational;
    registry.propagateBatch = @iTarget_propagateBatch;
    registry.referenceKepler = @iTarget_referenceKepler;
    registry.selectStep = @iTarget_selectStep;
    registry.workPrecision = @iTarget_workPrecision;
    % R8: the methods that print and take no other option
    registry.Budget_summary = @() iTarget_messagesOnly("Budget_summary");
    registry.Plan_summary = @() iTarget_messagesOnly("Plan_summary");
    registry.Solution_report = @() iTarget_messagesOnly("Solution_report");
    registry.Comparison_report = @() iTarget_messagesOnly("Comparison_report");
end

% ------------------------------------------------------------------------------------
function S = iTarget_Dynamics()
% The options of gjToolbox.Dynamics,
% generated from its arguments block by convertToEngine.py.
S.name = "Dynamics";
S.version = 1;
S.fields = {
    "Binding", "auto", "string", [1 1], ...
        "see the help of gjToolbox.Dynamics", ...
        {"Allowed", ["auto", "scalar", "vectorized", "mex",  "native"]}
    "ValidateGradient", true, "logical", [1 1], ...
        "see the help of gjToolbox.Dynamics", ...
        {}
    "GradientTolerance", 1e-6, "double", [1 1], ...
        "see the help of gjToolbox.Dynamics", ...
        {"Min", 0, "MinExclusive", true, "Max", realmax}
    "FiniteDifferenceFallback", true, "logical", [1 1], ...
        "see the help of gjToolbox.Dynamics", ...
        {}
    "ProbeState", [], "double", [NaN NaN], ...
        "see the help of gjToolbox.Dynamics", ...
        {"AllowEmpty", true, "Min", -realmax, "Max", realmax}
    "CountMode", "columns", "string", [1 1], ...
        "see the help of gjToolbox.Dynamics", ...
        {"Allowed", ["columns", "single", "none"]}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------
function S = iTarget_FunctionHandleSource()
% The options of gjToolbox.FunctionHandleSource,
% generated from its arguments block by convertToEngine.py.
S.name = "FunctionHandleSource";
S.version = 1;
S.fields = {
    "StateSize", [], "double", [NaN NaN], ...
        "see the help of gjToolbox.FunctionHandleSource", ...
        {"AllowEmpty", true, "AllowNaN", true}
    "Vectorized", "auto", "string", [1 1], ...
        "see the help of gjToolbox.FunctionHandleSource", ...
        {"Allowed", ["auto", "on", "off"]}
    "Breakpoints", [], "double", [1 NaN], ...
        "see the help of gjToolbox.FunctionHandleSource", ...
        {"AllowEmpty", true, "AllowNaN", true}
    "BreakpointKinds", strings(1, 0), "string", [1 NaN], ...
        "see the help of gjToolbox.FunctionHandleSource", ...
        {}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------
function S = iTarget_Grid_fromSpan()
% The options of gjToolbox.Grid.fromSpan,
% generated from its arguments block by convertToEngine.py.
S.name = "Grid_fromSpan";
S.version = 1;
S.fields = {
    "Breakpoints", [], "double", [1 NaN], ...
        "see the help of gjToolbox.Grid.fromSpan", ...
        {"AllowEmpty", true, "AllowNaN", true}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------
function S = iTarget_Grid_fromSeconds()
% The options of gjToolbox.Grid.fromSeconds,
% generated from its arguments block by convertToEngine.py.
S.name = "Grid_fromSeconds";
S.version = 1;
S.fields = {
    "Breakpoints", [], "double", [1 NaN], ...
        "see the help of gjToolbox.Grid.fromSeconds", ...
        {"AllowEmpty", true, "AllowNaN", true}
    "Origin", 0, "double", [1 1], ...
        "see the help of gjToolbox.Grid.fromSeconds", ...
        {"AllowNaN", true}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------
function S = iTarget_Grid_fromUTC()
% The options of gjToolbox.Grid.fromUTC,
% generated from its arguments block by convertToEngine.py.
S.name = "Grid_fromUTC";
S.version = 1;
S.fields = {
    "Breakpoints", [], "double", [1 NaN], ...
        "see the help of gjToolbox.Grid.fromUTC", ...
        {"AllowEmpty", true, "AllowNaN", true}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------
function S = iTarget_Grid_fromMjd()
% The options of gjToolbox.Grid.fromMjd,
% generated from its arguments block by convertToEngine.py.
S.name = "Grid_fromMjd";
S.version = 1;
S.fields = {
    "Breakpoints", [], "double", [1 NaN], ...
        "see the help of gjToolbox.Grid.fromMjd", ...
        {"AllowEmpty", true, "AllowNaN", true}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------
function S = iTarget_Grid()
% The options of gjToolbox.Grid,
% generated from its arguments block by convertToEngine.py.
S.name = "Grid";
S.version = 1;
S.fields = {
    "Breakpoints", [], "double", [1 NaN], ...
        "see the help of gjToolbox.Grid", ...
        {"AllowEmpty", true, "AllowNaN", true}
    "Origin", 0, "double", [1 1], ...
        "see the help of gjToolbox.Grid", ...
        {"AllowNaN", true}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------
function S = iTarget_Options()
% The options of gjToolbox.Options (D-332, written by hand from its defaults and
% checks). Each row states the class, and no size or range: the domain checks stay
% in gjToolbox.Options/validate, with their documented identifiers
% gjToolbox:options:order, :step, :tolerance, :epoch, :value. Events and OutputFcn
% are data (function handles) and not here.
S.name = "Options";
S.version = 1;
see = "see the help of gjToolbox.Options";
anyNumber = {"AllowNaN", true, "AllowEmpty", true};
anyText = {"AllowEmpty", true};
S.fields = {
    "Order", 8, "double", [NaN NaN], see, anyNumber
    "Step", 60, "double", [NaN NaN], see, anyNumber
    "Epoch", NaT, ["datetime" "double"], [NaN NaN], see, anyNumber
    "Startup", "centred", "string", [NaN NaN], see, anyText
    "CorrectorIters", 1, ["double" "string"], [NaN NaN], see, anyNumber
    "MaxCorrectorIters", 4, "double", [NaN NaN], see, anyNumber
    "CorrectorTol", 8 * eps, "double", [NaN NaN], see, anyNumber
    "RelTol", 1e-10, "double", [NaN NaN], see, anyNumber
    "AbsTol", 1e-9, "double", [NaN NaN], see, anyNumber
    "Variational", "none", "string", [NaN NaN], see, anyText
    "EstimateError", true, "logical", [NaN NaN], see, anyText
    "SmoothnessMonitor", true, "logical", [NaN NaN], see, anyText
    "OutputTimes", [], "double", [NaN NaN], see, anyNumber
    "OutputSelection", "all", ["string" "double"], [NaN NaN], see, anyNumber
    "MaxForceEvals", Inf, "double", [NaN NaN], see, anyNumber
    "Parallel", "off", "string", [NaN NaN], see, anyText
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------
function S = iTarget_altIrkGauss()
% The options of gjToolbox.altIrkGauss,
% generated from its arguments block by convertToEngine.py.
S.name = "altIrkGauss";
S.version = 1;
S.fields = {
    "Stages", 6, "double", [1 1], ...
        "see the help of gjToolbox.altIrkGauss", ...
        {"AllowNaN", true}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------
function S = iTarget_altMcpi()
% The options of gjToolbox.altMcpi,
% generated from its arguments block by convertToEngine.py.
S.name = "altMcpi";
S.version = 1;
S.fields = {
    "Degree", 32, "double", [1 1], ...
        "see the help of gjToolbox.altMcpi", ...
        {"AllowNaN", true}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------
function S = iTarget_coeffGenerate()
% The options of gjToolbox.coeffGenerate,
% generated from its arguments block by convertToEngine.py.
S.name = "coeffGenerate";
S.version = 1;
S.fields = {
    "Instrument", false, "logical", [1 1], ...
        "see the help of gjToolbox.coeffGenerate", ...
        {}
    "Target", "", "string", [1 1], ...
        "see the help of gjToolbox.coeffGenerate", ...
        {}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------
function S = iTarget_coeffVerify()
% The options of gjToolbox.coeffVerify,
% generated from its arguments block by convertToEngine.py.
S.name = "coeffVerify";
S.version = 1;
S.fields = {
    "FileID", -1, "double", [1 1], ...
        "File identifier from fopen the messages also go to (-1: none)", ...
        {"Integer", true}
    "ShowOnScreen", true, "logical", [1 1], ...
        "Print the messages on screen", ...
        {}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------
function S = iTarget_compare()
% The options of gjToolbox.compare,
% generated from its arguments block by convertToEngine.py.
S.name = "compare";
S.version = 1;
S.fields = {
    "Times", [], "double", [1 NaN], ...
        "see the help of gjToolbox.compare", ...
        {"AllowEmpty", true, "AllowNaN", true}
    "Frame", "rtn", "string", [1 1], ...
        "see the help of gjToolbox.compare", ...
        {"Allowed", ["rtn", "xyz"]}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------
function S = iTarget_modelEncke()
% The options of gjToolbox.modelEncke,
% generated from its arguments block by convertToEngine.py.
S.name = "modelEncke";
S.version = 1;
S.fields = {
    "R0", [], "double", [NaN 1], ...
        "see the help of gjToolbox.modelEncke", ...
        {"AllowEmpty", true, "AllowNaN", true}
    "V0", [], "double", [NaN 1], ...
        "see the help of gjToolbox.modelEncke", ...
        {"AllowEmpty", true, "AllowNaN", true}
    "ConicTime", 0, "double", [1 1], ...
        "see the help of gjToolbox.modelEncke", ...
        {"Min", -realmax, "Max", realmax}
    "Epoch", [], "double", [1 1], ...
        "see the help of gjToolbox.modelEncke", ...
        {"AllowEmpty", true, "Min", -realmax, "Max", realmax}
    "Tolerance", [], "double", [1 1], ...
        "see the help of gjToolbox.modelEncke", ...
        {"Derive", @(o) gjToolbox.EnckeSource.DefaultTolerance, "Min", 0, ...
            "MinExclusive", true, "Max", realmax}
    "Perturbation", "derived", "string", [1 1], ...
        "see the help of gjToolbox.modelEncke", ...
        {"Allowed", ["derived", "direct"]}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------
function S = iTarget_modelVariational()
% The options of gjToolbox.modelVariational,
% generated from its arguments block by convertToEngine.py.
S.name = "modelVariational";
S.version = 1;
S.fields = {
    "ActiveParameters", [], "double", [1 NaN], ...
        "see the help of gjToolbox.modelVariational", ...
        {"AllowEmpty", true, "AllowNaN", true}
    "Windows", zeros(0, 2), "double", [NaN NaN], ...
        "see the help of gjToolbox.modelVariational", ...
        {"AllowNaN", true}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------
function S = iTarget_propagateBatch()
% The options of gjToolbox.propagateBatch,
% generated from its arguments block by convertToEngine.py.
S.name = "propagateBatch";
S.version = 1;
S.fields = {
    "Verbose", false, "logical", [1 1], ...
        "see the help of gjToolbox.propagateBatch", ...
        {}
    "FileID", -1, "double", [1 1], ...
        "File identifier from fopen the messages also go to (-1: none)", ...
        {"Integer", true}
    "ShowOnScreen", true, "logical", [1 1], ...
        "Print the messages on screen", ...
        {}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------
function S = iTarget_referenceKepler()
% The options of gjToolbox.referenceKepler,
% generated from its arguments block by convertToEngine.py.
S.name = "referenceKepler";
S.version = 1;
S.fields = {
    "Tol", 1e-14, "double", [1 1], ...
        "see the help of gjToolbox.referenceKepler", ...
        {"Min", 0, "MinExclusive", true}
    "MaxIter", 60, "double", [1 1], ...
        "see the help of gjToolbox.referenceKepler", ...
        {"Min", 0, "MinExclusive", true}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------
function S = iTarget_selectStep()
% The options of gjToolbox.selectStep,
% generated from its arguments block by convertToEngine.py.
S.name = "selectStep";
S.version = 1;
S.fields = {
    "Orders", 6:2:12, "double", [1 NaN], ...
        "see the help of gjToolbox.selectStep", ...
        {"AllowNaN", true}
    "Steps", [], "double", [1 NaN], ...
        "see the help of gjToolbox.selectStep", ...
        {"AllowEmpty", true, "AllowNaN", true}
    "Probe", 0.02, "double", [1 1], ...
        "see the help of gjToolbox.selectStep", ...
        {"AllowNaN", true}
    "Mu", [], "double", [1 1], ...
        "see the help of gjToolbox.selectStep", ...
        {"AllowEmpty", true, "AllowNaN", true}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------
function S = iTarget_workPrecision()
% The options of gjToolbox.workPrecision,
% generated from its arguments block by convertToEngine.py.
S.name = "workPrecision";
S.version = 1;
S.fields = {
    "Methods", ["gauss-jackson", "ode113"], "string", [1 NaN], ...
        "see the help of gjToolbox.workPrecision", ...
        {}
    "Orders", [8 10 12], "double", [1 NaN], ...
        "see the help of gjToolbox.workPrecision", ...
        {"AllowNaN", true}
    "Steps", [240 120 60 30], "double", [1 NaN], ...
        "see the help of gjToolbox.workPrecision", ...
        {"AllowNaN", true}
    "Tolerances", [1e-6 1e-9 1e-12], "double", [1 NaN], ...
        "see the help of gjToolbox.workPrecision", ...
        {"AllowNaN", true}
    "Targets", [1e-3 1e-6 1e-9], "double", [1 NaN], ...
        "see the help of gjToolbox.workPrecision", ...
        {"AllowNaN", true}
    "OutputFile", "", "string", [1 1], ...
        "see the help of gjToolbox.workPrecision", ...
        {}
    };
S.rules = cell(0, 3);
end

% ----------------------------------------------------------------------------------
function S = iTarget_messagesOnly(name)
% The options of a method that prints and takes no other option (ci-admin R8):
% Budget.summary, Plan.summary, Solution.report, Comparison.report; NAME is its target.
S.name = name;
S.version = 1;
S.fields = {
    "FileID", -1, "double", [1 1], ...
        "File identifier from fopen the messages also go to (-1: none)", ...
        {"Integer", true}
    "ShowOnScreen", true, "logical", [1 1], ...
        "Print the messages on screen", ...
        {}
    };
S.rules = cell(0, 3);
end
