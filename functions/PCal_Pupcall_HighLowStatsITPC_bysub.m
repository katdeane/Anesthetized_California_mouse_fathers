
function PCal_Pupcall_HighLowStatsITPC_bysub(homedir,call_high,call_low)

layers = {'II' 'IV' 'Va' 'Vb' 'VI'};
bands  = {'Theta' 'Alpha' 'Beta' 'GammaLow' 'GammaHigh'};

DataT = readtable('VMPandPMP_Pupcall_1_ITPCmean.csv');

% % initiate a huge stats table for the lawls (for the stats) - 3 comparisons
% ITPCstat = table('Size',[(length(layers) * length(bands) * 3) 10],...
%     'VariableTypes',...
%             {'string','string','string','double','double','double','double',...
%             'double','double','double'});
% 
% % S = single, A = average, TH = thalamic, CO = cortical, CN = continue
% ITPCstat.Properties.VariableNames = ["Layer", "Osc", "Comp",...
%     "P", "df", "CD","mean1","sd1","mean2","sd2"];
% 
% cnt = 1;

% we want to chunk by layer and then by oscillatory frequency
for iLay = 1:length(layers)

    Datlay = DataT(matches(DataT.Layer, layers{iLay}),:);
    Grp1 = Datlay(matches(Datlay.Group, 'VMP'),:);
    Grp2 = Datlay(matches(Datlay.Group, 'PMP'),:);

    Peakfig = tiledlayout('flow');
    title(Peakfig,['Pupcall layer ' layers{iLay}])
    ylabel(Peakfig, 'ITPCmean'); xlabel(Peakfig,'Group')

    for iOsc = 1:length(bands)

        g1high  = [];
        g2high  = [];

        % pull out just the data per select calls
        for iCall = call_high

            Gp1call = Grp1((Grp1.Order_Presentation==iCall),:);
            Gp2call = Grp2((Grp2.Order_Presentation==iCall),:);
            grp1means = Gp1call.([bands{iOsc} '_mean']);
            grp2means = Gp2call.([bands{iOsc} '_mean']);

            % build out matrix to pool over 5 calls
            g1high = [g1high grp1means];
            g2high = [g2high grp2means];

        end

        % normalized
        g1high_norm = g1high ./ nanmean(g1high,1);
        g2high_norm = g2high ./ nanmean(g1high,1);

        g1meanshigh = nanmean(g1high,2);
        g1errorhigh = nanstd(g1high,0,2)/sqrt(length(g1meanshigh));
        g2meanshigh = nanmean(g2high,2);
        g2errorhigh = nanstd(g2high,0,2)/sqrt(length(g2meanshigh));

        nexttile
        errorbar(g1meanshigh,g1errorhigh,'o-','CapSize',1)
        hold on
        errorbar(g2meanshigh,g2errorhigh,'o-','CapSize',1)
        ylim([0 1])
        title([bands{iOsc} ' high amp'])

        % mean the highest amp calls means, normalize by virgin mean        
        g1meanshighnorm = mean(g1high_norm,2);
        g2meanshighnorm = mean(g2high_norm,2);
        plotmeang1highnorm = nanmean(g1meanshighnorm);
        plotmeang2highnorm = nanmean(g2meanshighnorm);
        ploterrorg1highnorm = nanstd(g1meanshighnorm)/sqrt(length(g1meanshighnorm));
        ploterrorg2highnorm = nanstd(g2meanshighnorm)/sqrt(length(g2meanshighnorm));

        nexttile
        bar([plotmeang1highnorm plotmeang2highnorm])
        hold on 
        errorbar([plotmeang1highnorm plotmeang2highnorm],...
            [ploterrorg1highnorm ploterrorg2highnorm],'LineStyle','none')
        ylim([0 1.5])
        

        g1low  = [];
        g2low  = [];

        % pull out just the data per select calls
        for iCall = call_low

            Gp1call = Grp1((Grp1.Order_Presentation==iCall),:);
            Gp2call = Grp2((Grp2.Order_Presentation==iCall),:);
            grp1means = Gp1call.([bands{iOsc} '_mean']);
            grp2means = Gp2call.([bands{iOsc} '_mean']);

            % build out matrix to pool over 5 calls
            g1low = [g1low grp1means];
            g2low = [g2low grp2means];

        end

        % normalized
        g1low_norm = g1low ./ nanmean(g1low,1);
        g2low_norm = g2low ./ nanmean(g1low,1);

        g1meanslow = nanmean(g1low,2);
        g1errorlow = nanstd(g1low,0,2)/sqrt(length(g1meanslow));
        g2meanslow = nanmean(g2low,2);
        g2errorlow = nanstd(g2low,0,2)/sqrt(length(g2meanslow));

        nexttile
        errorbar(g1meanslow,g1errorlow,'o-','CapSize',1)
        hold on
        errorbar(g2meanslow,g2errorlow,'o-','CapSize',1)
        ylim([0 1])
        title([bands{iOsc} ' low amp'])

        % mean the lowest amp calls means, normalize by virgin mean        
        g1meanslownorm = mean(g1low_norm,2);
        g2meanslownorm = mean(g2low_norm,2);
        plotmeang1lownorm = nanmean(g1meanslownorm);
        plotmeang2lownorm = nanmean(g2meanslownorm);
        ploterrorg1lownorm = nanstd(g1meanslownorm)/sqrt(length(g1meanslownorm));
        ploterrorg2lownorm = nanstd(g2meanslownorm)/sqrt(length(g2meanslownorm));

        nexttile
        bar([plotmeang1lownorm plotmeang2lownorm])
        hold on 
        errorbar([plotmeang1lownorm plotmeang2lownorm],...
            [ploterrorg1lownorm ploterrorg2lownorm],'LineStyle','none')
        ylim([0 1.5])
        
        % save normalized data tables for R
        cd(homedir); cd output; cd DataforStatsPMPVMP;
        if iOsc == 1
            Lay1T = array2table(repmat({'VMP'},12,1),VariableNames="Group");
            Lay1T.("Animal")      = {'VMP02'; 'VMP03'; 'VMP04'; 'VMP05'; 'VMP06'; ...
                'VMP08'; 'VMP02'; 'VMP03'; 'VMP04'; 'VMP05'; 'VMP06'; 'VMP08'};
            Lay1T.("Layer")       = repmat(layers(iLay),12,1);
            Lay1T.("volume")      = [repmat("High",6,1); repmat("Low",6,1)];
            Lay1T.([bands{iOsc} '_norm']) = [g1meanshighnorm; g1meanslownorm];
            Lay1T.([bands{iOsc} '_pool']) = [g1meanshigh; g1meanslow];
            Lay1T.([bands{iOsc} '_mean']) = [g1high(:,1); g1low(:,1)];

            Lay2T = array2table(repmat({'PMP'},16,1),VariableNames="Group");
            Lay2T.("Animal")      = {'PMP01'; 'PMP02'; 'PMP03'; 'PMP04'; 'PMP06'; ...
                'PMP07'; 'PMP08'; 'PMP09'; 'PMP01'; 'PMP02'; 'PMP03'; 'PMP04'; ...
                'PMP06'; 'PMP07'; 'PMP08'; 'PMP09'};
            Lay2T.("Layer")       = repmat(layers(iLay),16,1);
            Lay2T.("volume")      = [repmat("High",8,1); repmat("Low",8,1)];
            Lay2T.([bands{iOsc} '_norm']) = [g2meanshighnorm; g2meanslownorm];
            Lay2T.([bands{iOsc} '_pool']) = [g2meanshigh; g2meanslow];
            Lay2T.([bands{iOsc} '_mean']) = [g2high(:,1); g2low(:,1)];
        else
            Lay1T.([bands{iOsc} '_norm']) = [g1meanshighnorm; g1meanslownorm];
            Lay1T.([bands{iOsc} '_pool']) = [g1meanshigh; g1meanslow];
            Lay1T.([bands{iOsc} '_mean']) = [g1high(:,1); g1low(:,1)];
            Lay2T.([bands{iOsc} '_norm']) = [g2meanshighnorm; g2meanslownorm];
            Lay2T.([bands{iOsc} '_pool']) = [g2meanshigh; g2meanslow];
            Lay2T.([bands{iOsc} '_mean']) = [g2high(:,1); g2low(:,1)];
        end

        if iOsc == 5
            if iLay == 1
                grp1T = Lay1T;
                grp2T = Lay2T;
            elseif iLay > 1
                grp1T = [grp1T; Lay1T];
                grp2T = [grp2T; Lay2T];
                if iLay == 5
                    writetable(grp1T,'VMP_ITPC_PupCall_HighLow_bysub.csv');
                    writetable(grp2T,'PMP_ITPC_PupCall_HighLow_bysub.csv');
                end
            end
        end
    end % spectral bands 
    set(gcf,'Position',[100 100 1000 900])
    cd(homedir); cd figures;
    if ~exist('ITPCmeanfig','dir')
        mkdir('ITPCmeanfig')
    end
    cd ITPCmeanfig
    h = gcf;
    savefig(h,['VMPvPMP_Pupcall_L' layers{iLay} '_HighLowstats_bysub']);
    exportgraphics(h,['VMPvPMP_Pupcall_L' layers{iLay} '_HighLowstats_bysub.pdf'])
    close(h)
end % layers


cd(homedir)