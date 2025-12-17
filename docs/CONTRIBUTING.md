# Contributing to FoldX Stability Protocol

Thank you for your interest in contributing! This document provides guidelines for contributing to this project.

## How to Contribute

### Reporting Issues

If you find a bug or have a suggestion:

1. Check if the issue already exists in [GitHub Issues](../../issues)
2. If not, create a new issue with:
   - Clear, descriptive title
   - Steps to reproduce (for bugs)
   - Expected vs actual behavior
   - Your environment (OS, FoldX version, Python version)

### Submitting Changes

1. **Fork the repository**
2. **Create a feature branch**
   ```bash
   git checkout -b feature/your-feature-name
   ```
3. **Make your changes**
4. **Test your changes**
   ```bash
   # Run with example data
   ./scripts/02_run_foldx_buildmodel.sh examples/input/example.pdb A K135R
   python scripts/04_extract_results.py results/
   ```
5. **Commit with clear message**
   ```bash
   git commit -m "Add: description of your change"
   ```
6. **Push and create Pull Request**
   ```bash
   git push origin feature/your-feature-name
   ```

### Code Style

#### Shell Scripts
- Use `set -e` for error handling
- Include header comments with usage
- Quote variables: `"$VAR"` not `$VAR`
- Use meaningful variable names

#### Python Scripts
- Follow PEP 8 style guide
- Include docstrings for functions
- Handle exceptions gracefully
- Support both pandas and non-pandas modes

### Documentation

- Update README.md if adding new features
- Add docstrings to new functions
- Include usage examples
- Update FOLDX_PROTOCOL.md for methodology changes

## Types of Contributions

### Good First Issues

- Improving error messages
- Adding validation checks
- Documentation improvements
- Adding more example files

### Feature Requests

Before implementing new features, please open an issue to discuss:
- Use case and motivation
- Proposed implementation
- Backward compatibility considerations

### Protocol Improvements

If you have suggestions for improving the FoldX analysis protocol:
- Provide scientific justification
- Include references to relevant literature
- Consider backward compatibility

## Code of Conduct

- Be respectful and constructive
- Focus on the technical merit of contributions
- Welcome newcomers and help them get started

## Questions?

Feel free to open an issue with the "question" label if you need help.

## License

By contributing, you agree that your contributions will be licensed under the MIT License.
