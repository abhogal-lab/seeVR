function [bins, doubleBins] = seeVRFrequencyBins(frames)
%SEEVRFREQUENCYBINS Indices for the one-sided FFT and its paired bins.
validateattributes(frames, {'numeric'}, {'scalar','integer','>=',2});
bins = 1:(floor(frames/2)+1);
doubleBins = 2:(numel(bins) - (mod(frames,2) == 0));
end
