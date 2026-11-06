function handles = plot_gradient_scatter3(gradients, components, networks, network_index)
% Plot selected gradient components using the seven-network atlas labels.
colors = [0.4745 0.0706 0.5176; 0.2745 0.5098 0.7059; ...
    0.0039 0.4627 0.0588; 0.7686 0.2275 0.9804; ...
    0.8627 0.9686 0.6392; 0.8980 0.5765 0.1294; ...
    0.7961 0.2431 0.3059];
labels = {'VIS','SMN','DAN','VAN','LIM','FPN','DMN'};
assert(numel(components) == 3, 'Select three gradient components.');
figure('Units','inches','Position',[0 0 8 8]);
handles = gobjects(numel(networks),1);
hold on;
for k = 1:numel(networks)
    network = networks(k);
    select = network_index(:) == network;
    handles(k) = scatter3(gradients(select,components(1)), ...
        gradients(select,components(2)),gradients(select,components(3)), ...
        40,'MarkerEdgeColor','none','MarkerFaceColor',colors(network,:));
end
xlabel(sprintf('Gradient %d',components(1)));
ylabel(sprintf('Gradient %d',components(2)));
zlabel(sprintf('Gradient %d',components(3)));
xlim([-0.12 0.12]); ylim([-0.12 0.12]); zlim([-0.1 0.12]);
legend(handles,labels(networks),'Location','northeast');
hold off;
end
