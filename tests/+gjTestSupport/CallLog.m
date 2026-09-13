classdef CallLog < handle
%CALLLOG Test double: records every accel call a RecordingSource receives.
%   A handle on purpose: it is what the "no handle state" check of
%   gjToolbox.checkSource must catch, and what the call-sequence tests read.
%
%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 09:30 UTC by Claude Fable 5.1 (Anthropic).

    properties
        T = zeros(0, 1)
        Columns = zeros(0, 1)
        Prepared = 0
        Released = 0
    end

    methods
        function add(obj, t, m)
            obj.T(end + 1, 1) = t;
            obj.Columns(end + 1, 1) = m;
        end
    end
end
