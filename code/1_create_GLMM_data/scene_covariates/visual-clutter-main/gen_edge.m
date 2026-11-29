function gen_edge(imgdir, outdir)
    % Canny edge maps for all *.png in imgdir -> <stem>.mat (edge_map) in outdir.
    % Matches: edge(I,'canny',[0.10 0.27], 1)  (fine edges, low/high thresholds 0.10/0.27, sigma=1).
    if ~exist(outdir, 'dir'); mkdir(outdir); end
    files = dir(fullfile(imgdir, '*.png'));
    for i = 1:numel(files)
        I = imread(fullfile(imgdir, files(i).name));
        if size(I, 3) == 3; I = rgb2gray(I); end
        I = im2double(I);
        E = edge(I, 'canny', [0.10 0.27], 1);        % logical edge map (1 = edge)
        edge_map = double(E);
        [~, stem, ~] = fileparts(files(i).name);
        save(fullfile(outdir, [stem '.mat']), 'edge_map');
        fprintf('%d/%d %s (%.4f edge frac)\n', i, numel(files), stem, mean(edge_map(:)));
    end
    disp('EDGE_DONE');
end
