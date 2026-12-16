# Domain Docs

How the engineering skills should consume this repo's domain documentation when exploring the codebase.

**Layout: single-context.** The glossary is `GLOSSARY.md` at the repo root. ADRs live under `docs/adr/`.

## Before exploring, read these

- **`GLOSSARY.md`** at the repo root: the domain terms, each with the synonyms to avoid.
- **`docs/adr/`**: the ADRs that touch the area you are about to work in.

## Use the glossary's vocabulary

When your output names a domain concept (an issue title, a refactor proposal, a hypothesis, a test name, a code comment), use the term as `GLOSSARY.md` defines it. Its `_Avoid_` lines list the synonyms to leave out.

If the concept you need isn't in the glossary yet, that's a signal: either you're inventing language the project doesn't use (reconsider) or there's a real gap (note it for `/domain-modeling`).

## Flag ADR conflicts

If your output contradicts an existing ADR, surface it explicitly rather than silently overriding:

> _Contradicts ADR-0007 (event-sourced orders), but worth reopening because…_
