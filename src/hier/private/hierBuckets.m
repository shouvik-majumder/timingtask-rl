function bk = hierBuckets(M, nMax)
%HIERBUCKETS  Sessions grouped by number of design rows into padded arrays for the batched filter.
%
%   bk = hierBuckets(M, nMax)
%
%   Sessions are sorted by length and split into groups of at most nMax. Per group, with Sb
%   sessions and T = longest session: X (d x Sb x T), y, ts, om (1 on rows of the session, 0 on
%   padding), lm (1 on fitting rows), row (index of the design row, 0 on padding), all T x Sb,
%   ses (session indices), last (last step with a fitting row), tEnd (step of the last fitting row
%   of each session, 0 without one).
n = M.i1 - M.i0 + 1; [~, ord] = sort(n); S = M.nS; d = size(M.X, 2); bk = struct('X', {}, 'y', {}, 'ts', {}, 'om', {}, 'lm', {}, 'row', {}, 'ses', {}, 'last', {}, 'tEnd', {});
for i = 1:nMax:S
    j = ord(i:min(i + nMax - 1, S)); Sb = numel(j); T = max(n(j)); X = zeros(d, Sb, T); y = zeros(T, Sb); ts = ones(T, Sb); om = zeros(T, Sb); lm = zeros(T, Sb); row = zeros(T, Sb); tEnd = zeros(1, Sb);
    for c = 1:Sb
        r = (M.i0(j(c)):M.i1(j(c)))'; nn = numel(r); X(:, c, 1:nn) = reshape(M.X(r, :)', d, 1, nn); y(1:nn, c) = M.y(r); ts(1:nn, c) = M.tsec(r); om(1:nn, c) = 1; lm(1:nn, c) = M.fit(r); row(1:nn, c) = r;
        e = find(M.fit(r), 1, 'last'); if ~isempty(e), tEnd(c) = e; end
    end
    bk(end + 1) = struct('X', X, 'y', y, 'ts', ts, 'om', om, 'lm', lm, 'row', row, 'ses', j(:)', 'last', max(tEnd), 'tEnd', tEnd); %#ok<AGROW>
end
end
