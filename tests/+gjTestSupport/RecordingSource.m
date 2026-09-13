classdef RecordingSource < gjToolbox.DynamicsSource
%RECORDINGSOURCE Test double: a zero-cost source that logs its calls.
%   Holds a gjTestSupport.CallLog HANDLE in a public property, which is
%   deliberately non-conforming (Rule 5) so the harness can be shown to
%   catch it; the log is what the lifecycle and counting tests read.
%   accel returns Value (n-by-1, default zeros) broadcast over the columns,
%   or NaN in column NanColumn when asked.
%
%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 09:30 UTC by Claude Fable 5.1 (Anthropic).

    properties (SetAccess = protected)
        StateSize = 3
        ParameterRule = "none"
        Log
        Value (3, 1) double = zeros(3, 1)
        NanColumn = []
    end

    methods
        function obj = RecordingSource(log, options)
            arguments
                log (1, 1) gjTestSupport.CallLog
                options.Value (3, 1) double = zeros(3, 1)
                options.NanColumn = []
            end
            obj.Log = log;
            obj.Value = options.Value;
            obj.NanColumn = options.NanColumn;
        end

        function obj = prepare(obj, ~)
            obj.Log.Prepared = obj.Log.Prepared + 1;
            obj.ParameterSpec = gjToolbox.DynamicsSource.parameterSpec( ...
                zeros(1, 0), zeros(1, 0), "none");
            obj.IsPrepared = true;
        end

        function A = accel(obj, t, R, ~)
            obj.Log.add(t, size(R, 2));
            A = repmat(obj.Value, 1, size(R, 2));
            if ~isempty(obj.NanColumn) && size(R, 2) >= obj.NanColumn
                A(1, obj.NanColumn) = NaN;
            end
        end

        function tf = hasGradient(~)
            tf = false;
        end

        function obj = release(obj)
            obj.Log.Released = obj.Log.Released + 1;
        end
    end
end
