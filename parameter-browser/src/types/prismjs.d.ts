declare module 'prismjs' {
  interface LanguageDefinition {
    [key: string]: any;
  }

  interface Languages {
    [key: string]: LanguageDefinition;
    r: LanguageDefinition;
  }

  interface PrismStatic {
    languages: Languages;
    highlight(text: string, grammar: LanguageDefinition, language: string): string;
  }

  const Prism: PrismStatic;
  export = Prism;
}

declare module 'prismjs/components/prism-r';
declare module 'prismjs/themes/prism.css';