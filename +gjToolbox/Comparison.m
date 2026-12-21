classdef Comparison
%COMPARISON The difference between two arcs, in the frame orbit people read.
%   Returned by gjToolbox.compare. It is a value object rather than a bare
%   struct for one reason: plot(cmp) has to dispatch somewhere, and P-29
%   asks for the standard three-panel RTN error plot to be one call.
%
%   WHY RTN AND NOT XYZ. A position difference in inertial XYZ is three
%   numbers that mix the orbit's own geometry into the error: a 10 m
%   along-track lag appears in all three components and in different
%   proportions every few minutes. The same difference in radial /
%   along-track / cross-track separates the three failure modes an orbit
%   analyst knows by name - an energy error grows along-track, a plane error
%   is cross-track, a radius error is radial - so BOTH are reported and the
%   RTN one is what the plot draws.
%
%   THE ALONG-TRACK EXPONENT IS THE DIAGNOSTIC THAT PAYS FOR THIS CLASS.
%   Along-track error grows like t when the energy is right and like t^2
%   when it is drifting, because a wrong semi-major axis is a wrong mean
%   motion and the phase error accumulates on top of the position error.
%   Fitting the exponent turns "the error is large" into "the error is large
%   FOR THIS REASON" - it is how the 930x defect of the predecessor toolbox
%   was found.
%
%   SYNTAX
%     cmp = gjToolbox.compare(solA, solB)
%     s   = cmp.series()
%     cmp.plot()
%     cmp.plot(ax)
%     text = cmp.report()
%
%   PROPERTIES
%     T          double [N x 1]  Comparison times, s from the epoch.
%     Position   double [N x 3]  A minus B, inertial XYZ, m.
%     Velocity   double [N x 3]  A minus B, inertial XYZ, m/s.
%     PositionRtn double [N x 3] The same difference in radial / along-track
%                                / cross-track, m. The triad is built from
%                                SOLUTION A, the reference.
%     VelocityRtn double [N x 3] m/s.
%     Frame      string [1 x 1]  Which frame the plot draws. "rtn" | "xyz".
%     Stats      struct [1 x 1]  .MaxPosition, .RmsPosition, .MaxVelocity,
%                                .RmsVelocity - scalars over the norm;
%                                .MaxRtn, .RmsRtn - 1-by-3, per axis;
%                                .AlongTrackExponent - the fitted p in
%                                |along-track| ~ t^p, NaN when fewer than
%                                three samples are positive in both;
%                                .AlongTrackResidual - the RMS of the
%                                log-log fit, so a meaningless exponent is
%                                visible as a large residual rather than
%                                read as a clean power law.
%
%   METHODS
%     series   The data the plot draws, as a struct of three N-by-1 columns
%              and their labels. INPUTS none. OUTPUT s struct [1x1] with
%              .T, .Y double [N x 3], .Labels string [1 x 3], .Units string.
%              THE GATE TESTS THIS, not the rendering: see decision D-71.
%     plot     The three-panel error plot. INPUT ax (optional) a
%              matlab.graphics.axis.Axes array [1 x 3]. OUTPUT none.
%     report   A one-call text summary. INPUTS none. OUTPUT text string
%              [1 x 1] when an output is asked for; printed otherwise.
%
%   ERRORS
%     gjToolbox:comparison:axes  PLOT was given something that is not three
%                                axes.
%
%   ALGORITHM
%     Nothing is computed here: gjToolbox.compare fills every property and
%     this class only presents them. That split is deliberate - a value
%     object that recomputes on access has two answers to the same question
%     depending on when it was asked.
%
%   EXAMPLE
%     mu = 3.986004418e14;
%     r0 = [6878e3; 0; 0];
%     v0 = [0; sqrt(mu / 6878e3); 0];
%     solA = gjToolbox.propagate(gjToolbox.referenceTwoBody(mu), ...
%         [0 3600], r0, v0, gjToolbox.Options(Step = 30));
%     solB = gjToolbox.propagate(gjToolbox.referenceTwoBody(mu), ...
%         [0 3600], r0, v0, gjToolbox.Options(Step = 120));
%     cmp = gjToolbox.compare(solA, solB);
%     disp(cmp.Stats.MaxPosition)             % metres, A minus B
%     cmp.plot();
%
%   REFERENCES
%     Vallado, D. A. (2013). Fundamentals of Astrodynamics and
%     Applications, 4th ed., section 3.4.
%
%   See also GJTOOLBOX.COMPARE, GJTOOLBOX.FRAMES, GJTOOLBOX.SOLUTION.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-11 15:55 UTC by Claude (Anthropic).

    properties (SetAccess = immutable)
        T
        Position
        Velocity
        PositionRtn
        VelocityRtn
        Frame (1, 1) string = "rtn"
        Stats
    end

    methods
        function obj = Comparison(fields)
            %COMPARISON Built by gjToolbox.compare; not for direct use.
            arguments
                fields (1, 1) struct
            end
            obj.T = fields.T;
            obj.Position = fields.Position;
            obj.Velocity = fields.Velocity;
            obj.PositionRtn = fields.PositionRtn;
            obj.VelocityRtn = fields.VelocityRtn;
            obj.Frame = fields.Frame;
            obj.Stats = fields.Stats;
        end

        function s = series(obj)
            %SERIES The three columns the plot draws, with their labels.
            if obj.Frame == "xyz"
                s = struct('T', obj.T, 'Y', obj.Position, ...
                    'Labels', ["x", "y", "z"], 'Units', "m");
            else
                s = struct('T', obj.T, 'Y', obj.PositionRtn, ...
                    'Labels', ["radial", "along-track", "cross-track"], ...
                    'Units', "m");
            end
        end

        function plot(obj, ax)
            %PLOT The standard three-panel error plot.
            %   RENDERING IS NOT EXERCISED BY THE GATE (decision D-71):
            %   nothing else in this toolbox draws, so no run has proved the
            %   graphics stack works under run-matlab-command -batch, and an
            %   assumption-based skip would produce an incomplete that the
            %   gate forbids. series() is what the tests pin.
            arguments
                obj (1, 1) gjToolbox.Comparison
                ax = []
            end
            s = obj.series();
            if isempty(ax)
                f = figure('Name', 'gjToolbox.compare');
                ax = [subplot(3, 1, 1, 'Parent', f), ...
                    subplot(3, 1, 2, 'Parent', f), ...
                    subplot(3, 1, 3, 'Parent', f)];
            elseif numel(ax) ~= 3
                error('gjToolbox:comparison:axes', ...
                    ['PLOT draws three panels and was given %d axes. ' ...
                     'Pass a 1-by-3 axes array, or nothing and let it ' ...
                     'make its own figure.'], numel(ax));
            end
            for k = 1:3
                plot(ax(k), s.T, s.Y(:, k));
                ylabel(ax(k), sprintf('%s [%s]', s.Labels(k), s.Units));
                grid(ax(k), 'on');
            end
            xlabel(ax(3), 'time from epoch [s]');
            title(ax(1), sprintf('max %.3g m, along-track exponent %.2f', ...
                obj.Stats.MaxPosition, obj.Stats.AlongTrackExponent));
        end

        function out = report(obj, varargin)
            %REPORT One call that says how far apart the two arcs are.
            %   obj.report(FileID = fid, ShowOnScreen = false) prints through
            %   gjToolbox.internal.logbook (ci-admin R8) when called without an
            %   output: FileID, a file identifier from fopen the text also goes to
            %   (-1, default: none); ShowOnScreen, print it on screen (default true).
            options = gjToolbox.internal.optionsEntry("Comparison_report", ...
                string.empty, varargin);
            lines = strings(0, 1);
            lines(end + 1) = "Arc comparison, A minus B";
            lines(end + 1) = sprintf("  %d sample(s) over [%.17g %.17g] s", ...
                numel(obj.T), obj.T(1), obj.T(end));
            lines(end + 1) = sprintf("  position  max %.4g m, rms %.4g m", ...
                obj.Stats.MaxPosition, obj.Stats.RmsPosition);
            lines(end + 1) = sprintf("  velocity  max %.4g m/s, rms %.4g m/s", ...
                obj.Stats.MaxVelocity, obj.Stats.RmsVelocity);
            names = ["radial", "along", "cross"];
            for k = 1:3
                lines(end + 1) = sprintf("    %-7s max %.4g m, rms %.4g m", ...
                    names(k), obj.Stats.MaxRtn(k), obj.Stats.RmsRtn(k)); %#ok<AGROW>
            end
            lines(end + 1) = sprintf( ...
                "  along-track grows as t^%.2f (log-log rms %.3g)", ...
                obj.Stats.AlongTrackExponent, obj.Stats.AlongTrackResidual);
            % THE READING, not just the number: an exponent near 2 is the
            % signature that sent this project looking for an energy defect.
            if obj.Stats.AlongTrackExponent > 1.6
                lines(end + 1) = ...
                    "    ~t^2 - consistent with a DRIFTING ENERGY";
            end
            text = strjoin(lines, newline);
            if nargout > 0
                out = text;
            else
                gjToolbox.internal.logbook(sprintf("%s\n", text), options.FileID, ...
                    options.ShowOnScreen);                              % R8
            end
        end
    end
end
