# JavaScript API

Load `algorithm.js` with a regular script tag. It makes the offline learner and decoder available as `TSGCEWD`.

```javascript
const model = TSGCEWD.fit(trainingTrials, 100, 10, "relative");
const modes = TSGCEWD.decompose(trainingTrials, 100, model.boundaries);
const classifier = TSGCEWD.train(modes, labels);
const testModes = TSGCEWD.decompose(testTrials, 100, model.boundaries);
const predictions = TSGCEWD.predict(classifier, TSGCEWD.standard(classifier, testModes));
```

Trials are nested arrays indexed by trial, channel and sample. Use the same channel order and sample rate throughout. `model.centres`, `model.boundaries`, `model.evidence` and `model.fallback` expose the selected partition and its supporting evidence. Select `"minmax"` to use the v1.0 candidate scaling. The classifier expects binary training labels.

`realtime.js` provides the causal replay implementation used by the [project demonstration](https://tariqbrighton-rgb.github.io/tsgcewd/live.html). Its timing and results refer to recorded-data replay. From the repository root, run `python tests/test_languages.py --browser` to check JavaScript outputs against the MATLAB reference fixtures in Chromium.
