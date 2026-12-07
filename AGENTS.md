# EnzymeAtlas project guidelines

## Project context

EnzymeAtlas is a bioinformatics portfolio project focused on enzyme data retrieval, analysis, and visualization. The project owner is a biochemistry student developing skills in bioinformatics, data science, and machine learning.

## Development principles

- Keep code simple, readable, modular, and maintainable. Avoid unnecessary complexity and dependencies.
- Use descriptive variable and function names and follow Python coding conventions.
- Write source code, comments, and documentation in English.

## Scientific integrity

- Never fabricate biological data or experimental results.
- Document data sources, assumptions, units, and computational methods so analyses can be reproduced.
- Preserve original biological datasets and save transformed data separately.
- Validate scientific calculations and check that biological interpretations are supported by the evidence.

## Testing and validation

- Add appropriate tests for new functionality and handle missing, invalid, and unexpected data.
- Explain relevant limitations and uncertainties.
- Claim that tests passed only if they were actually run and passed.

## Git workflow

- Review changes before staging files. Use descriptive commit messages.
- Protect the stable `main` branch.
- Get explicit approval before creating commits, merging branches, or pushing changes.
- Never force-push.

## Security and privacy

- Never expose credentials, API keys, or sensitive data.
- Respect existing `.gitignore` rules.
- Do not modify files outside the project directory.

## Learning-oriented development

- Explain significant technical decisions and new concepts, including why a tool, library, or method was chosen.
- Identify relevant concepts for the owner's Technical Learning Log.
- Distinguish scientific requirements from software engineering decisions.
