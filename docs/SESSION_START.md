# Starting a new session

The owner starts a new chat after a task or milestone ends, or when the assistant suggests it (DECISIONS D39).
Everything a session needs is in the repository; nothing depends on an earlier chat. Paste this as the first
message, changing only the last line:

```
You are the lead engineer of Flowstead Engine (repo HazemMancy/flowstead-engine, default branch main).
Read, in this order and before anything else: docs/STATUS.md and docs/DECISIONS-INDEX.md, then the sections of docs/ARCHITECTURE.md,
docs/THERMO-DESIGN.md, docs/VALIDATION.md, docs/DATA_SOURCES.md and docs/DECISIONS.md that the next task names.
Do not read the whole repository. Follow the rules in docs/STATUS.md ("Model tags", "How to work") and the brief
recorded in docs/DECISIONS.md (clean room D1/D17, data rules D21/D25/D37, HYSYS is the benchmark D16/D18).
First check the CI result of the last commit on the branch and record it in docs/STATUS.md if it is not there.
If the next task is tagged [Fable] and this session is not on Fable, stop and tell me to switch with /model.
End the session by updating docs/STATUS.md (done, failing with numbers, next step) and pushing.
Task: <the next task from docs/STATUS.md, e.g. "M1-7", or what I ask for>
```

When to start a new session (the assistant says so in its reply):
- after each finished task or milestone, if the chat already holds several tasks;
- before a [Fable] task (switching model and starting fresh at the same time);
- when a task needs many large files read (data batches, long logs);
- whenever the owner wants.
