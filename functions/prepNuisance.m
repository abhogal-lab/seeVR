% Copyright (C) Alex A. Bhogal, 2023, University Medical Center Utrecht,
% a.bhogal@umcutrecht.nl
% <prepNuisance: adds nuisance signal derivatives, drift term, and input probe dispersion>
%
% This program is free software: you can redistribute it and/or modify
% it under the terms of the GNU General Public License as published by
% the Free Software Foundation, either version 3 of the License, or
% (at your option) any later version.
%
% This program is distributed in the hope that it will be useful,
% but WITHOUT ANY WARRANTY; without even the implied warranty of
% MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
% GNU General Public License for more details.
%
% You should have received a copy of the GNU General Public License
% along with this program.  If not, see <https://www.gnu.org/licenses/>.
%
% *************************************************************************
% This function perpares nuisance signals before the data scrubbing process.
%
% nuisance: an array of nuisance regressors (i.e. motion,
% HR, respiratory etc.)
%
% probe: timeseries to which nuisance parameters are correlated
%
% opts: options structure containing required variables for this specific
% function; i.e. opts.motioncorr
%
% innuisance: regressors having a correlation lower than the threshold
%
% outnuisance: regressors having a correlation higher than the threshold
function [keep, leave, opts] = prepNuisance(nuisance,probe, opts)
if nargin < 3, opts = struct(); end
opts = seeVRInitOpts(opts);

if isfield(opts,'filter_regressors'); else; opts.filter_regressors = 1; end
if isfield(opts,'add_drift'); else; opts.add_drift = 1; end % add a linear drift term
if isfield(opts,'legendre_order'); else; opts.legendre_order = 1; end % increasing this adds additional legendre polynomials
if isfield(opts,'add_derivatives'); else; opts.add_derivatives = 1; end % if = 1 motion trans/rot, if = 2 or 3 then add time derivative and square, respectively
if isfield(opts,'motioncorr'); else; opts.motioncorr  = 0.3; end %exclude traces with higher correlation values
if opts.motioncorr > 1 || opts.motioncorr < 0
    opts.motioncorr = 0.3;
end

% generate derivatives
validateattributes(opts.add_derivatives,{'numeric'},{'scalar','integer','>=',1,'<=',3},mfilename,'opts.add_derivatives');
validateattributes(opts.legendre_order,{'numeric'},{'scalar','integer','nonnegative'});
validateattributes(nuisance,{'numeric'},{'2d','finite','real','nonempty'});
if isvector(nuisance), nuisance = nuisance(:); end
inputLabels = "Input " + (1:size(nuisance,2));
if isfield(opts,'nuisance_input_labels') && ~isempty(opts.nuisance_input_labels)
    inputLabels = reshape(string(opts.nuisance_input_labels),1,[]);
    if numel(inputLabels) ~= size(nuisance,2)
        error('seeVR:NuisanceLabels','Provide one label per input nuisance column.');
    end
end
labels = inputLabels;
if opts.add_derivatives > 1
    dtnuisance = zeros(size(nuisance));
    for column = 1:size(nuisance,2)
        dtnuisance(:,column) = gradient(nuisance(:,column));
    end
end

switch opts.add_derivatives
    case 1
        disp('using input nuisance signals')
        motion = nuisance;
    case 2
        disp('using input nuisance signals and temporal derivative')
        motion = [nuisance dtnuisance];
        labels = [labels "Derivative of " + inputLabels];
    case 3
        disp('using input nuisance signals and temporal derivative and square of input signal')
        sqnuisance = nuisance.*nuisance; % square of motion
        motion = [nuisance dtnuisance sqnuisance];
        labels = [labels "Derivative of " + inputLabels "Squared " + inputLabels];
end

if opts.add_drift ~= 0
    disp('adding drift term')
    if opts.legendre_order == 0; opts.legendre_order = 1; end
    for ii=1:opts.legendre_order
    drift_term(ii,:) = LegendreN(ii, 1:size(nuisance,1));
    end
    %concatenate motion params with drift term
    %np0 = [motion drift_term' flip(drift_term')];
    np0 = [motion drift_term'];
    labels = [labels "Drift " + (1:opts.legendre_order)];

else
    disp('no drift term added')
    np0 = motion;
end

%rescale nuisance parameters
disp('rescaling nuisance between -1 & 1')
for kk=1:size(np0,2)
    np0(:,kk) = rescale(np0(:,kk),-1,1);
end

% filter regressors
if opts.filter_regressors
    disp('filtering regressors based on correlation value supplied in opts.motioncorr')
    [keep, leave, opts] = filtRegressor(np0, probe, opts);
else
    keep = np0;
    leave = np0(:,[]);
    opts.nuisance_kept = 1:size(np0,2);
    opts.nuisance_rejected = [];
end
opts.nuisance_column_labels = cellstr(labels);
end

