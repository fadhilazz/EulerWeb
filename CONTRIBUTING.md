# Contributing to Euler Deconvolution

🎉 Thank you for considering contributing to the Euler Deconvolution project! We welcome contributions from the geophysics and software development communities.

## 🤝 How to Contribute

### 🐛 Reporting Bugs

1. **Check existing issues** - Search [existing issues](https://github.com/yourusername/euler-deconvolution/issues) first
2. **Use the bug report template** - This helps us understand and reproduce the issue
3. **Provide sample data** - If possible, include a minimal dataset that reproduces the bug
4. **Include environment details** - OS, Python version, browser (for web interface)

### 💡 Suggesting Features

1. **Check existing feature requests** - Avoid duplicates
2. **Use the feature request template** - Clearly describe the use case
3. **Consider the scope** - Features should benefit the broader geophysics community
4. **Provide examples** - Mockups or examples help clarify the request

### 🔧 Code Contributions

#### Getting Started

1. **Fork the repository**
   ```bash
   git clone https://github.com/yourusername/euler-deconvolution.git
   cd euler-deconvolution
   ```

2. **Set up development environment**
   ```bash
   # Backend
   cd backend
   pip install -e .
   
   # Frontend (optional)
   cd ..
   npm install
   ```

3. **Create a feature branch**
   ```bash
   git checkout -b feature/amazing-new-feature
   ```

#### Development Guidelines

**Python Code Style**
- Follow [PEP 8](https://pep8.org/) style guide
- Use type hints where appropriate
- Write docstrings for all functions and classes
- Maximum line length: 88 characters (Black formatter)

**JavaScript/TypeScript Code Style**
- Use TypeScript for type safety
- Follow React best practices
- Use Prettier for formatting
- Use ESLint for code quality

**Testing**
- Write tests for new features
- Ensure existing tests pass
- Test with both real and synthetic data
- Include edge cases

**Documentation**
- Update README.md if needed
- Add docstrings to new functions
- Include code examples for complex features
- Update CHANGELOG.md

#### Code Review Process

1. **Submit a Pull Request**
   - Use a clear title and description
   - Reference related issues
   - Include screenshots for UI changes
   - Add tests and documentation

2. **Code Review**
   - Maintainers will review your code
   - Address feedback promptly
   - Be open to suggestions

3. **Merge**
   - Once approved, your PR will be merged
   - Your contribution will be credited

## 🧪 Testing

### Running Tests

```bash
# Backend tests
python demo_application.py

# Frontend tests
npm test

# Integration tests
python terminal_demo.py
```

### Test Data

Use the provided sample datasets:
- `bram.grd` - Real gravity data (64×64)
- `cyl5noise.dat` - Synthetic profile data
- Synthetic generators in `backend/src/edgrav/synthetic.py`

## 📁 Project Structure

```
euler-deconvolution/
├── backend/                 # Python FastAPI backend
│   ├── src/
│   │   ├── app/            # FastAPI application
│   │   └── edgrav/         # Core algorithms
├── src/                    # React frontend
├── scripts/                # Setup and deployment scripts
├── visualizations/         # Generated plots
├── .github/               # GitHub templates and workflows
└── docs/                  # Documentation
```

## 🎯 Areas for Contribution

### High Priority
- **Performance optimization** - Faster algorithms, parallel processing
- **Additional file formats** - Support for more geophysical formats
- **Mobile responsiveness** - Better mobile web interface
- **Documentation** - Tutorials, examples, API docs

### Medium Priority
- **Advanced filtering** - New clustering algorithms
- **Visualization enhancements** - 3D rendering, animations
- **Cloud deployment** - Docker, Kubernetes support
- **Internationalization** - Multi-language support

### Low Priority
- **Plugin system** - Extensible architecture
- **Real-time processing** - Stream processing capabilities
- **Machine learning** - AI-powered parameter optimization

## 🔬 Scientific Contributions

We especially welcome contributions from geophysicists and domain experts:

- **Algorithm improvements** - Better mathematical formulations
- **Validation studies** - Comparison with other software
- **Real-world examples** - Case studies and datasets
- **Best practices** - Interpretation guidelines

## 📚 Resources

### Geophysics Background
- Thompson, D.T. (1982). EULDPH technique
- Reid, A.B. et al. (1990). 3D Euler deconvolution
- Pasteka & Kusnirak MATLAB implementation

### Technical Documentation
- [FastAPI Documentation](https://fastapi.tiangolo.com/)
- [React Documentation](https://reactjs.org/docs/)
- [NumPy Documentation](https://numpy.org/doc/)
- [SciPy Documentation](https://docs.scipy.org/)

## 🏆 Recognition

Contributors will be:
- Listed in the project's contributors section
- Credited in the CHANGELOG.md
- Mentioned in release notes
- Added to the project's acknowledgments

## 📞 Getting Help

- **GitHub Discussions** - For general questions and ideas
- **GitHub Issues** - For bugs and feature requests
- **Email** - For private or sensitive matters

## 📜 Code of Conduct

### Our Pledge

We pledge to make participation in our project a harassment-free experience for everyone, regardless of age, body size, disability, ethnicity, gender identity and expression, level of experience, nationality, personal appearance, race, religion, or sexual identity and orientation.

### Our Standards

**Positive behaviors:**
- Using welcoming and inclusive language
- Being respectful of differing viewpoints
- Gracefully accepting constructive criticism
- Focusing on what is best for the community
- Showing empathy towards other community members

**Unacceptable behaviors:**
- Trolling, insulting/derogatory comments, and personal attacks
- Public or private harassment
- Publishing others' private information without permission
- Other conduct which could reasonably be considered inappropriate

### Enforcement

Project maintainers are responsible for clarifying standards and will take appropriate action in response to unacceptable behavior.

## 🙏 Thank You

Thank you for taking the time to contribute! Every contribution, no matter how small, helps make this project better for the entire geophysics community.

---

**Questions?** Open an issue or start a discussion. We're here to help! 🚀