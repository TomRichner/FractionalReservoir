function tau_d_two_halves_noise(A, B, Wh, maps)
% TAU_D_TWO_HALVES_NOISE Give the whole network the two halves' noise increments, neuron by neuron.
%
%   tau_d_two_halves_noise(A, B, Wh, maps)
%
% For the three models of tau_d_two_halves_build, with the Wiener noise
% or the release noise on: the halves' increments are drawn (each from
% its own seed) and placed on the matching neurons of the whole through
% SRNNPairsTestAccess.noise_override, so that run() integrates the whole
% against exactly the increments the halves see.
%
% See also: tau_d_two_halves_build, test_tau_d_two_halves
A.build_noise_for_test(); B.build_noise_for_test(); Wh.build_noise_for_test();
nA = A.noise_increments; nB = B.noise_increments; nW = Wh.noise_increments;
ov = struct();
if ~isempty(nW.xi1)
    ov.xi1 = zeros(size(nW.xi1)); ov.xi2 = zeros(size(nW.xi2));
    ov.xi1(maps.pA, :) = nA.xi1; ov.xi1(maps.pB, :) = nB.xi1;
    ov.xi2(maps.pA, :) = nA.xi2; ov.xi2(maps.pB, :) = nB.xi2;
end
if isfield(nW, 'release')
    ov.dRc = zeros(size(nW.release.dRc));
    ov.dRc(maps.pA, :) = nA.release.dRc;
    ov.dRc(maps.pB, :) = nB.release.dRc;
end
Wh.noise_override = ov;
end
