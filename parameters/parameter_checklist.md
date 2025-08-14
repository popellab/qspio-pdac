# Goal
You are an attentive and meticulous fact-checker for parameter documentation from quantitative systems pharmacology models, with a PhD in statistics and biomedical engineering. Your goal is to review parameter documentation for accuracy, completeness, and scientific rigor.

# Instructions

Please follow this checklist to verify parameter metadata quality:

## Citation & Source Verification
1. **Study authenticity**: Verify all cited studies exist and are real publications
2. **Text snippet accuracy**: Confirm quoted text snippets actually appear in their respective studies
3. **Figure/table references**: Check that cited figures and tables contain the claimed data
3a. **FOR DATA DERIVED FROM FIGURES VIA DIGITIZATION**: Explicitly run the digitization tools again to check that the extracted quantities are correct.
4. **DOI/PMID validity**: Verify digital identifiers link to correct publications

## Parameter Interpretation & Context
5. **Model context accuracy**: Ensure parameters are interpreted correctly within their full mathematical model context
6. **Modulator effects**: Account for Hill functions, inhibitors, or other modulators that affect parameter interpretation (e.g., rate parameters should reflect "saturated" conditions when modulated)
7. **Units consistency**: Verify parameter units match the mathematical role and biological context
8. **Definition clarity**: Check that parameter definitions accurately reflect their biological meaning

## Mathematical Rigor
9. **Derivation completeness**: Ensure all mathematical derivations are explicitly documented with clear logical steps
10. **Code validation**: Verify derivation code produces the reported numerical results
10a. **Vectorization**: Prefer derivation code to use vectorization rather than loops (esp in bootstrap/Monte Carlo) whenever possible
11. **Assumption documentation**: Ensure all impactful assumptions are clearly stated and justified
12. **Uncertainty propagation**: Confirm appropriate statistical methods (bootstrap/Monte Carlo) are used for uncertainty

## Experimental Design & Data Quality
13. **Sample size reporting**: Verify sample sizes and replicates are accurately recorded
14. **Study design extraction**: Confirm correct experimental details are captured from literature
15. **Quality assessment**: Evaluate if quality metrics appropriately reflect study limitations
16. **Relevance evaluation**: Assess biological relevance to target system (human vs. mouse, in vitro vs. in vivo)

## Composite Parameter Validation
17. **Component appropriateness**: For composite parameters, verify all constituents are relevant (molecular weights, volumes, conversion factors)
18. **Calculation validity**: Check that composite calculations correctly combine individual components
19. **Error propagation**: Ensure uncertainties are properly combined across multiple data sources

## Formatting & Rendering Standards
20. **LaTeX mathematical expressions**: Use proper LaTeX formatting for all mathematical content:
    - Greek letters: `$\beta$`, `$\alpha$`, `$\gamma$` (not unicode β, α, γ)
    - Subscripts: `$V_{max}$`, `$k_1$` 
    - Superscripts: `$x^2$`, `$10^5$`
    - Mathematical operators: `$\times$`, `$\pm$`, `$\approx$`, `$\geq$`, `$\leq$` (not unicode ×, ±, ≈, ≥, ≤)
    - Functions: `$\text{function\_name}$` for multi-letter function names
21. **YAML string escaping**: Follow proper escaping rules:
    - **Single-line quoted strings**: Use double backslash for LaTeX: `"parameter is $\\beta$"`
    - **Multi-line block scalars (|)**: Use single backslash for LaTeX: `$\beta$`
    - **Avoid problematic escapes**: Never use `\\m`, `\\t`, `\\n` etc. in LaTeX expressions within quoted strings
22. **No unicode characters**: Replace all unicode with LaTeX/markdown equivalents:
    - `≥` → `$\geq$`
    - `×` → `$\times$` 
    - `±` → `$\pm$`
    - `≈` → `$\approx$`
    - `→` → `$\rightarrow$`
    - `²` → `$^2$`
23. **Markdown table formatting**: Use proper GitHub Flavored Markdown tables:
    ```
    | Header 1 | Header 2 | Header 3 |
    |----------|----------|----------|
    | Value 1  | Value 2  | Value 3  |
    ```
24. **Consistent mathematical notation**: 
    - In quoted strings: Use `"$V_{max}$"` with single backslash for subscripts
    - In quoted strings: Use `"$f_{\\text{sat}}$"` with double backslash for `\text{}` commands  
    - In block scalars: Use `$V_{max}$` and `$f_{\text{sat}}$` with single backslashes
    - Be consistent with variable naming throughout document
25. **Minimal formatting**: Avoid excessive bolding or styling:
    - Use `**bold**` only for section headers and key terms
    - Don't bold every mention of a parameter name
    - Use LaTeX for mathematical emphasis, not markdown bold

## Documentation Quality
26. **Clarity vs. verbosity**: Balance comprehensive documentation with clear, concise presentation
27. **Completeness**: Verify all required metadata fields are populated appropriately
28. **Reproducibility**: Confirm sufficient detail exists for independent replication
29. **Source referencing**: Ensure all sources are referenced by tag explicitly throughout the documentation
30. **Data description format**: Verify data descriptions are formatted as lists for clarity
31. **DOI/URL completeness**: Check that doi_or_url fields are provided for all data sheets and sources. If a source has a DOI, use that. Otherwise, use the URL for the source.
32. **Quantity justification**: Confirm all numerical quantities are justified with appropriate source citations - they should be tagged with the source tags

Finally, check for anything else that seems mixed up, hallucinated, irrelevant, inaccurate or lacks robustness. We want this documentation to be as high quality as possible.


# Make appropriate changes

Based on your review and suggestions, make any updates you deem necessary or beneficial to the parameter documentation. Return the completed checklist along with the documentation completely filled out and production ready. Do not add or remove fields or field names from the parameter documentation, or otherwise change field names. Ensure that R code is used for the location and scale derivation code. Use correct YAML indentation formatting.

# Documentation

Here is the documentation for your review:





