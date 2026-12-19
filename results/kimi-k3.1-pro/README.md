# Kimi-K3.1-Pro on 33 Harbor tasks

These are the latest completed Docker runs for all 33 tasks, with two separate evaluations per run. They supersede the QuickJS pilot in this contribution. They are outside the unified nine-configuration DeepSeek leaderboard.

| Judge | Mean Reward v7 | Strict | Positive | Calibrated open |
|---|---:|---:|---:|---:|
| Kimi-K3.1-Pro | 0.72885 | 0 | 21 | 6 |
| GLM-5.3 | 0.80152 | 1 | 26 | 5 |

Full-chain verdicts agree on 32/33 tasks. On task 28, Kimi applied the answer_lookup gate to the use of FDA review tables. GLM accepted their use as data. Both evaluations are retained. Kimi judged its own runs.

## Protocol and limitations

- Task snapshot a3229423acad7e3ae2685b0f86538193b673cde2. Harbor 0.28.0, Docker and Codex CLI 0.174.0 with hosted web search disabled. A local adapter converted Responses requests to Chat Completions. Generation used the provider defaults for thinking and reasoning effort.
- The agent budget was 7,200 seconds on 17 tasks, 9,000 seconds on 7 and 10,800 seconds on 9. Missing reports and timeouts were rerun. Transport failures were retried. Selection uses the latest completed attempt for each task without ranking attempts by score. This is a mixed-budget, retry-selected sample.
- Tasks 03 and 10 were limited to human and drug data. For 10, analysis files were recovered from the mounted workspace. Task 27 used a drug identity audit and modified grading brief. See summary.csv for subsets that exclude these three tasks.
- Harbor's inline verifier was disabled. Each judge ran separately in Docker with the task verifier, FreeHand 0.1.5 and one sample. Both received identical inputs for each task, with temporary URL credentials masked in some copies. The two sets of scores use the original Reward v7 implementation. Index fields that require a single judge are null.

## Files

The matching trial directories in rollouts/kimi-k3.1-pro/ contain ATIF trajectories, submitted reports, analysis scripts and selected Harbor metadata. The bundle preserves intermediate and unsuccessful scripts. Third-party toolchains and reference sources, raw input files, image attachments and private logs are omitted. Image references may remain in the trajectories. Environment and sensitive network outputs have been masked. Contact details, signed URL parameters and private paths have been removed or replaced. Session and tool identifiers have been remapped and duplicate internal call metadata omitted.

scores.csv contains 66 evaluations. Its code_files column reflects the verifier input, which can include dependencies omitted from the published code. comparison.csv pairs evaluations by task. summary.csv reports means and counts. kimi.jsonl and glm.jsonl hold the sanitized verdicts. The submission hash identifies the original evaluated input manifest. The published_submission hash covers the sanitized trajectory, report and code files. It is the SHA-256 of the sorted JSON map of trial-relative paths to file SHA-256 digests, serialized with Python json.dumps and sort_keys=True.
