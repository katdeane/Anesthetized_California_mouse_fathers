function PCal_NB_HighLowStats(homedir,Groups,low,high)
% ROIs are from the onset of one pupcall to the onset of the next with a
% maximum of 100 ms time windows (for lower freq click trains). Currently
% 40 Hz click trains are being analyzed on the onset peak response (highest
% out of first 3 click time windows), 10th, 20th, 40th, and 80th peak
% amplitude and the ratio of each of those to the first click. 
% Compared at both single trial and trial-averaged levels. 
% Input:    csv's from ..\output\TracePeaks for single trial and
%           trial-averaged data from running Avrec_Layers and
%           Group_Avrec_Layers respectively. 
% Output:   Figures in ..\figures\PeakPlots: traces of peak amp over
%           clicks and boxplots of peak amplitudes across clicks.
%           Data in ..\output\TracePeaks as *v*_ClickTrain_5_Stats.csv

cd(homedir); 

% single trial data
grp1sgl = readtable([Groups{1} '_NoiseBurst_AVRECPeak.csv']);
grp2sgl = readtable([Groups{2} '_NoiseBurst_AVRECPeak.csv']);

% set some stuff up
layers = {'All','II','IV','Va','Vb','VI'};

for iLay = 1:length(layers)
    % pull out current layer
    sgl1lay = grp1sgl(matches(grp1sgl.Layer, layers{iLay}),:);
    sgl2lay = grp2sgl(matches(grp2sgl.Layer, layers{iLay}),:);

    grp1size = length(unique(sgl1lay.Animal));
    grp2size = length(unique(sgl2lay.Animal));

    % stack groups for pics
    sgl1high = sgl1lay(sgl1lay.ClickFreq == high,:);
    sgl2high = sgl2lay(sgl2lay.ClickFreq == high,:);

    sgl1low = sgl1lay(sgl1lay.ClickFreq == low,:);
    sgl2low = sgl2lay(sgl2lay.ClickFreq == low,:);
   
    %% let's make a nice figure
    Peakfig = tiledlayout('flow');
    title(Peakfig,[layers{iLay} ' Channels'])
    
    % single trial data

    % loudest calls    
    xboxPA = [nanmean(sgl1high.PeakAmp), nanmean(sgl2high.PeakAmp)];

    semPA = [nanstd(sgl1high.PeakAmp)/sqrt(grp1size), ...
        nanstd(sgl2high.PeakAmp)/sqrt(grp2size)];

    nexttile
    bar(xboxPA)
    hold on
    errorbar(xboxPA,semPA,'LineStyle','none')
    ylabel('Peak Amplitude [mV/mm²]')
    xlabel('Group / Loud NB')
    xticklabels({Groups{1} Groups{2}})
    title('Single Trial Peaks')

    % quietest calls
    xboxPA = [nanmean(sgl1low.PeakAmp), nanmean(sgl2low.PeakAmp)];

    semPA = [nanstd(sgl1low.PeakAmp)/sqrt(grp1size), ...
        nanstd(sgl2low.PeakAmp)/sqrt(grp2size)];

    nexttile
    bar(xboxPA)
    hold on
    errorbar(xboxPA,semPA,'LineStyle','none')
    ylabel('Peak Amplitude [mV/mm²]')
    xlabel('Group / Quiet NB')
    xticklabels({Groups{1} Groups{2}})
    title('Single Trial Peaks')

    % finally,  let's normalized by the virgin group and pool them also
    
    % loud
    sgl1high_norm = sgl1high.PeakAmp ./ nanmean(sgl1high.PeakAmp);  
    sgl2high_norm = sgl2high.PeakAmp ./ nanmean(sgl1high.PeakAmp);

    xboxPA = [nanmean(sgl1high_norm), nanmean(sgl2high_norm)];

    semPA = [nanstd(sgl1high_norm)/sqrt(length(sgl1high_norm)), ...
        nanstd(sgl2high_norm)/sqrt(length(sgl2high_norm))];

    nexttile
    bar(xboxPA)
    hold on
    errorbar(xboxPA,semPA,'LineStyle','none')
    ylabel('Normalized PA [mV/mm²]')
    xlabel('Group / Loud NB')
    xticklabels({Groups{1} Groups{2}})
    title('Single Trial Peaks')
    ylim([0 3])

    % quiet
    sgl1low_norm = sgl1low.PeakAmp ./ nanmean(sgl1low.PeakAmp);  
    sgl2low_norm = sgl2low.PeakAmp ./ nanmean(sgl1low.PeakAmp);

    xboxPA = [nanmean(sgl1low_norm), nanmean(sgl2low_norm)];

    semPA = [nanstd(sgl1low_norm)/sqrt(length(sgl1low_norm)), ...
        nanstd(sgl2low_norm)/sqrt(length(sgl2low_norm))];

    nexttile
    bar(xboxPA)
    hold on
    errorbar(xboxPA,semPA,'LineStyle','none')
    ylabel('Normalized PA [mV/mm²]')
    xlabel('Group / Quiet NB')
    xticklabels({Groups{1} Groups{2}})
    title('Single Trial Peaks')
    ylim([0 3])

    % save figure
    cd(homedir); cd figures; 
    if ~exist('PeakPlots','dir')
        mkdir('PeakPlots')
    end
    cd PeakPlots
    h = gcf;
    savefig(h,[Groups{1} 'v' Groups{2} '_' layers{iLay} '_NB_HighLow']);
    % exportgraphics(h,[Groups{1} 'v' Groups{2} '_' layers{iLay} '_NoiseBurst_HighLow.pdf'])
    close(h)

    % save normalized data tables for R
    cd(homedir); cd output; 
    if ~exist('DataforStatsPMPVMP', 'dir')
        mkdir('DataforStatsPMPVMP');
    end
    cd DataforStatsPMPVMP
    % VMP 
    grp1Lay = [sgl1high; sgl1low]; 
    % remove old data, not normalized
    grp1Lay(:,[5 6 8 9]) = [];
    grp1Lay.("volume") = [repmat("High",size(sgl1high,1),1);repmat("Low",size(sgl1low,1),1)]; 
    % add new normalized data 
    newTabCol = [sgl1high_norm; sgl1low_norm];
    grp1Lay.("NormPeakAmp") = newTabCol;
    
    % PMP 
    grp2Lay = [sgl2high; sgl2low]; 
    % remove old data, not normalized
    grp2Lay(:,[5 6 8 9]) = [];
    grp2Lay.("volume") = [repmat("High",size(sgl2high,1),1);repmat("Low",size(sgl2low,1),1)]; 
    % add new normalized data 
    newTabCol = [sgl2high_norm; sgl2low_norm];
    grp2Lay.("NormPeakAmp") = newTabCol;
    
    if iLay == 1
        grp1T = grp1Lay;
        grp2T = grp2Lay;
    elseif iLay > 1 
        grp1T = [grp1T; grp1Lay];
        grp2T = [grp2T; grp2Lay];
        if iLay == 6
            writetable(grp1T,[Groups{1} '_NoiseBurst_HighLow.csv']);
            writetable(grp2T,[Groups{2} '_NoiseBurst_HighLow.csv']);
        end
    end
    
end

cd(homedir)