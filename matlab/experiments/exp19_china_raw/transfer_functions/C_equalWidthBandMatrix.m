function bands=C_equalWidthBandMatrix(K,bandHz)
edges=linspace(bandHz(1),bandHz(2),K+1);
bands=[edges(1:end-1)' edges(2:end)'];
end
