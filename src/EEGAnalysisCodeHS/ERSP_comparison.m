function ERSP_comparison(EEG, ctr_EEG, channel_index, cycles, varargin )
%   This function customizes ERSP analysis function from EEGLAB to run
%   comparison ERSP. See newtimef.m for more details. 
%   
%
%   INPUT:
%       -EEG is the target epoch loaded in a standard EEG format
%       -ctr_EEG is the control epoch used to compare target EEG
%       -channel_index is an integer list that specifies which channel to
%       look at for ERSP
%       -cycles is a tuple that specifies wavelet cycles and compromising
%       factor for wavelet and FFT
%       -varargin: any additional inputs to the newtimef func
%
%   OUTPUT:
%       -comparied ERSP plots are generated
%
%   Created by HS

% use the whole epoch length
tlimits = [EEG.times(1) EEG.times(end)];


options = [ ',' vararg2str(varargin) ];

pointrange1 = round(max((tlimits(1)/1000-EEG.xmin)*EEG.srate, 1));
pointrange2 = round(min((tlimits(2)/1000-EEG.xmin)*EEG.srate+1, EEG.pnts));
pointrange = [pointrange1:pointrange2];
	 
% call kernel function to run ERSP analysis
target_data = mean(EEG.data(channel_index,:,:), 1);
ctr_data = mean(ctr_EEG.data(channel_index,:,:), 1);
com = sprintf('newtimef( {target_data, ctr_data}, length(pointrange), [tlimits(1) tlimits(2)], EEG.srate, cycles %s);', options);
eval(com)

return;

