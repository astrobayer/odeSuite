classdef tNative < matlab.unittest.TestCase
%TNATIVE Tests for the native stepping kernel's MATLAB face.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%
%   EVERY TEST HERE ASSERTS SOMETHING IN BOTH WORLDS, and that is deliberate.
%   The kernel is a MEX: it exists on a machine that has built it and does not
%   on one that has not. The obvious shape - assume the build and skip
%   otherwise - is the one shape this project cannot use, because the green
%   gate counts an incomplete test as not green (rule 3 of CLAUDE.md), so a
%   skip would turn every unbuilt tree red for a reason that is not a defect.
%   Each test therefore checks the built path where the kernel is built and
%   the REFUSAL where it is not, and both branches assert.
%
%   WHAT THIS LEAVES UNCOVERED, said plainly rather than discovered later: on
%   a machine without the kernel, the native arithmetic is not exercised at
%   all by this class. CI builds the kernel before the gate runs, so CI does
%   exercise it - but "green here" and "green there" then mean different
%   things, and deciding what the gate should DEMAND of an unbuilt tree is a
%   policy question for issue #31 round 3 rather than something to settle in
%   a test file.
%
%   SYNTAX
%     results = runtests('tNative')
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
%     The comparison against gjToolbox.coreStep on the reference problems -
%     the instrument issue #31 part 3 asks for - is round 3. This class covers
%     the face: what the wrapper answers, and what the gateway refuses.
%
%   EXAMPLE
%     runtests('tNative')
%
%   See also GJTOOLBOX.NATIVESTEPPER, GJTOOLBOX.DYNAMICSSOURCE,
%   GJTOOLBOX.CORESTEP.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-14 18:45 UTC by Claude (Anthropic).

    methods (TestClassSetup)
        function addPaths(tc)
            import matlab.unittest.fixtures.PathFixture
            here = fileparts(mfilename('fullpath'));
            root = fileparts(here);
            tc.applyFixture(PathFixture(fullfile(root, 'toolbox')));
            tc.applyFixture(PathFixture(here));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'unit'})

        function tAvailableAnswersWithoutBuildingAnything(tc)
            % [UNIT] The one question that is safe to ask either way.
            %   It must not throw when the kernel is absent - that is the
            %   whole point of having it - and it must answer with a
            %   logical rather than with an empty or a double, because
            %   callers will branch on it.
            tf = gjToolbox.nativeStepper("available");
            tc.verifyClass(tf, 'logical');
            tc.verifyTrue(isscalar(tf));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tTheTestModelPointerIsUsableOrTheRefusalIsNamed(tc)
            % [CONTRACT] A nonzero uint64, or gjToolbox:native:notBuilt.
            %   UINT64 AND NOT DOUBLE is the part worth asserting: an
            %   address above 2^53 loses its low bits in a double without
            %   saying so, and the address it then names is somebody
            %   else's memory. The same rule refuses a double EntryPtr in
            %   gjToolbox.DynamicsSource.checkNativeEntry.
            if ~gjToolbox.nativeStepper("available")
                tc.verifyError(@() gjToolbox.nativeStepper("model"), ...
                    'gjToolbox:native:notBuilt', ...
                    'an unbuilt kernel did not say so by name');
                return
            end
            ptr = gjToolbox.nativeStepper("model");
            tc.verifyClass(ptr, 'uint64');
            tc.verifyTrue(isscalar(ptr));
            tc.verifyNotEqual(ptr, uint64(0), ...
                'the gateway handed back a null entry');
        end

        function tAnUnknownCommandIsRefusedByName(tc)
            % [CONTRACT] The gateway's dispatch, exercised where it exists.
            %   A gateway that accepted anything and did nothing would pass
            %   every other test in this file.
            if ~gjToolbox.nativeStepper("available")
                tc.verifyError(@() gjToolbox.nativeStepper("bogus"), ...
                    'gjToolbox:native:notBuilt');
                return
            end
            tc.verifyError(@() gjToolbox.nativeStepper("bogus"), ...
                'gjToolbox:native:usage');
        end
    end
end
