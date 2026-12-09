classdef SRNNPairsTestAccess < SRNNCellTypePairs
    % SRNNPairsTestAccess Test-only subclass exposing SRNNCellTypePairs's
    % protected statics, the counterpart of SRNN2TestAccess.
    %
    % Only lyapunov_sample_grid is needed so far: test_lya_window checks that
    % the two duck-typed sibling classes lay out identical Lyapunov segment
    % grids, which is the property that was broken before the window fix.
    % (dynamics_fast is already public on SRNNCellTypePairs, so it needs no
    % passthrough.)
    %
    % For the tests of the per-neuron dendritic time constant
    % (test_SRNNCellTypePairs_tau_d, test_tau_d_two_halves) it also lets a
    % test replace W, S0 and the input of a built model, and supply the
    % noise increments of a run (noise_override).
    %
    properties
        % NOISE_OVERRIDE Increments a test supplies in place of the drawn
        % ones (the two-disconnected-halves test of the per-neuron tau_d
        % gives a network the increments of two other networks, neuron by
        % neuron). A struct with any of
        %   xi1, xi2   n x n_steps, both: the Wiener normals
        %   dRc        n x n_steps: the centered release increments
        % Empty (the default) leaves build_noise exactly the class's own.
        noise_override = []

        % START_VECTOR_OVERRIDE The initial tangent direction of 'benettin'
        % and 'qr' (N x 1), in place of each method's own start. Empty
        % (the default) leaves the class's behavior.
        start_vector_override = []
    end

    methods (Access = protected)
        function v0 = lyapunov_start_vector(obj)
            v0 = obj.start_vector_override;
        end
    end

    methods
        function set_W_for_test(obj, W)
            % Replace the drawn connectivity of a built model (a
            % block-diagonal W, or W = 0) and rebuild the cached params,
            % which is where the dynamics read it.
            if ~isequal(size(W), [obj.n, obj.n])
                error('SRNNPairsTestAccess:BadW', 'W must be n x n.');
            end
            obj.W = sparse(W);
            obj.cached_params = obj.get_params();
        end

        function set_S0_for_test(obj, S0)
            % Replace the initial state of a built model.
            if numel(S0) ~= numel(obj.S0)
                error('SRNNPairsTestAccess:BadS0', 'S0 must have %d entries.', numel(obj.S0));
            end
            obj.S0 = S0(:);
        end

        function set_input_for_test(obj, u_ex)
            % Replace the external input of a built model, n x numel(t_ex),
            % and its interpolant (built as build_stimulus builds it).
            if ~isequal(size(u_ex), [obj.n, numel(obj.t_ex)])
                error('SRNNPairsTestAccess:BadInput', 'u_ex must be n x numel(t_ex).');
            end
            obj.u_ex = u_ex;
            obj.u_interpolant = griddedInterpolant(obj.t_ex, obj.u_ex', 'linear', 'none');
        end

        function build_noise(obj)
            % The class's own build_noise, then the increments of
            % noise_override in place of the drawn ones. The kick handle is
            % rebuilt as the class builds it, from the supplied dRc.
            build_noise@SRNNCellTypePairs(obj);
            ov = obj.noise_override;
            if isempty(ov) || isempty(obj.noise_increments)
                return;
            end
            nz = obj.noise_increments;
            if isfield(ov, 'xi1')
                if ~isequal(size(ov.xi1), size(nz.xi1)) || ~isequal(size(ov.xi2), size(nz.xi2))
                    error('SRNNPairsTestAccess:BadOverride', ...
                        'noise_override.xi1 and xi2 must have the size of the drawn increments, [%s].', ...
                        num2str(size(nz.xi1)));
                end
                nz.xi1 = ov.xi1;
                nz.xi2 = ov.xi2;
            end
            if isfield(ov, 'dRc')
                if ~isfield(nz, 'release') || ~isequal(size(ov.dRc), size(nz.release.dRc))
                    error('SRNNPairsTestAccess:BadOverride', ...
                        'noise_override.dRc needs the release noise on and the size of the drawn increments.');
                end
                params = obj.cached_params;
                dRc = ov.dRc;
                nz.kick = @(S, j) SRNNCellTypePairs.release_kick(S, dRc(:, j), params);
                nz.release.dRc = dRc;
            end
            obj.noise_increments = nz;
        end

        function build_tau_d_for_test(obj)
            % The protected build_tau_d alone, so a test can see what the
            % draw does to the global random stream (inside build() the
            % stimulus reseeds the stream right after, which would hide a
            % draw that left it elsewhere).
            obj.build_tau_d();
        end

        function build_noise_for_test(obj)
            % Expose the protected build_noise so a test can inspect the drawn
            % increments without running a whole simulation.
            obj.build_noise();
        end
    end

    methods (Static)
        function [idx, t_lya, acc_start] = lya_grid(t, dt, deci, tau, T, warmup)
            [idx, t_lya, acc_start] = SRNNCellTypePairs.lyapunov_sample_grid( ...
                t, dt, deci, tau, T, warmup);
        end

        function D = kaplan_yorke(lambda)
            % The 'qr' branch's Kaplan-Yorke dimension, so test_lyapunov_topk
            % can compare the top-K branch's D_KY against it.
            D = SRNNCellTypePairs.compute_kaplan_yorke_dimension_internal(lambda);
        end
    end
end
