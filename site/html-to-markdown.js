#!/usr/bin/env node
const fs = require('fs');
const path = require('path');
const yaml = require('js-yaml');

const PAPER_ID = 'D19';
const PROJECT_CODE = 'TEP-LENS';
const DEFAULT_CODENAME = 'Lisboa';

function manuscriptBasename(versionStr) {
    const pattern = /^(v?[\d.]+)(?:\s*\(([^)]+)\))?$/;
    const match = String(versionStr || '').trim().match(pattern);
    const ver = match ? match[1].replace(/^v/, '') : '0.1';
    const codename = match && match[2] ? match[2] : DEFAULT_CODENAME;
    return `${PAPER_ID}-${PROJECT_CODE}-v${ver}-${codename}`;
}

class HTMLToMarkdownConverter {
    constructor() { this.output = ''; }

    rewriteMarkdownAssetPaths(markdown, figurePrefix) {
        return markdown.replace(
            /(!\[[^\]]*\]\()figures\//g,
            `$1${figurePrefix}/`
        );
    }

    decodeEntities(text) {
        const named = {
            amp: '&', lt: '<', gt: '>', quot: '"', apos: "'",
            nbsp: ' ', thinsp: ' ', ensp: ' ', emsp: ' ',
            mdash: '—', ndash: '–', minus: '−',
            lsquo: '‘', rsquo: '’', ldquo: '“', rdquo: '”',
            sbquo: '‚', bdquo: '„', hellip: '…', sect: '§', deg: '°',
            bull: '•', middot: '·', dagger: '†', Dagger: '‡', permil: '‰',
            plusmn: '±', times: '×', divide: '÷',
            ne: '≠', le: '≤', ge: '≥', sim: '∼', approx: '≈', asymp: '≈', equiv: '≡',
            prop: '∝', varpi: 'ϖ', gg: '≫', ll: '≪', gsim: '≳', lsim: '≲',
            infin: '∞', radic: '√', sup1: '¹', sup2: '²', sup3: '³',
            prime: '′', Prime: '″', sum: '∑', prod: '∏', part: '∂', nabla: '∇',
            int: '∫', forall: '∀', exist: '∃', empty: '∅', isin: '∈', notin: '∉',
            perp: '⊥', oplus: '⊕', otimes: '⊗', Box: '□',
            sup: '⊃', sub: '⊂', supe: '⊇', sube: '⊆', cap: '∩', cup: '∪',
            wedge: '∧', vee: '∨', odot: '⊙', sdot: '⋅', circ: '∘', ell: 'ℓ',
            hbar: 'ħ', micro: 'µ', pm: '±', oint: '∮', Oscr: '𝒪',
            rarr: '→', larr: '←', harr: '↔', rArr: '⇒', lArr: '⇐', hArr: '⇔',
            alpha: 'α', beta: 'β', gamma: 'γ', delta: 'δ', epsilon: 'ε', zeta: 'ζ',
            eta: 'η', theta: 'θ', iota: 'ι', kappa: 'κ', lambda: 'λ', mu: 'μ',
            nu: 'ν', xi: 'ξ', pi: 'π', rho: 'ρ', sigma: 'σ', tau: 'τ',
            upsilon: 'υ', phi: 'φ', chi: 'χ', psi: 'ψ', omega: 'ω',
            Gamma: 'Γ', Delta: 'Δ', Theta: 'Θ', Lambda: 'Λ', Xi: 'Ξ',
            Pi: 'Π', Sigma: 'Σ', Phi: 'Φ', Psi: 'Ψ', Omega: 'Ω',
            vartheta: 'ϑ', thetasym: 'ϑ', varphi: 'ϕ',
            aacute: 'á', Aacute: 'Á', agrave: 'à', Agrave: 'À', acirc: 'â', Acirc: 'Â', auml: 'ä', Auml: 'Ä', atilde: 'ã', Atilde: 'Ã', aring: 'å', Aring: 'Å',
            eacute: 'é', Eacute: 'É', egrave: 'è', Egrave: 'È', ecirc: 'ê', Ecirc: 'Ê', euml: 'ë', Euml: 'Ë',
            iacute: 'í', Iacute: 'Í', igrave: 'ì', Igrave: 'Ì', icirc: 'î', Icirc: 'Î', iuml: 'ï', Iuml: 'Ï',
            oacute: 'ó', Oacute: 'Ó', ograve: 'ò', Ograve: 'Ò', ocirc: 'ô', Ocirc: 'Ô', ouml: 'ö', Ouml: 'Ö', otilde: 'õ', Otilde: 'Õ',
            uacute: 'ú', Uacute: 'Ú', ugrave: 'ù', Ugrave: 'Ù', ucirc: 'û', Ucirc: 'Û', uuml: 'ü', Uuml: 'Ü',
            yacute: 'ý', Yacute: 'Ý', yuml: 'ÿ',
            ccedil: 'ç', Ccedil: 'Ç', ntilde: 'ñ', Ntilde: 'Ñ', nacute: 'ń', Nacute: 'Ń',
            scaron: 'š', Scaron: 'Š', ccaron: 'č', Ccaron: 'Č', rcaron: 'ř', Rcaron: 'Ř', zcaron: 'ž', Zcaron: 'Ž',
            oslash: 'ø', Oslash: 'Ø', aelig: 'æ', AElig: 'Æ', szlig: 'ß',
            check: '✔', cross: '✘'
        };
        return text
            .replace(/&([a-zA-Z]+);/g, (match, name) => named[name] !== undefined ? named[name] : match)
            .replace(/&#(\d+);/g, (match, num) => {
                try { return String.fromCodePoint(Number(num)); } catch(e) { return match; }
            })
            .replace(/&#x([0-9a-fA-F]+);/g, (match, hex) => {
                try { return String.fromCodePoint(parseInt(hex, 16)); } catch(e) { return match; }
            });
    }

    cleanInlineHtml(html) {
        return this.decodeEntities(
            html
                .replace(/<(strong|b)[^>]*>([\s\S]*?)<\/(strong|b)>/gi, '**$2**')
                .replace(/<(em|i)[^>]*>([\s\S]*?)<\/(em|i)>/gi, '*$2*')
                .replace(/<code[^>]*>([\s\S]*?)<\/code>/gi, '`$1`')
                .replace(/<br\s*\/?>/gi, ' ')
                .replace(/<sub[^>]*>([\s\S]*?)<\/sub>/gi, '<sub>$1</sub>')
                .replace(/<sup[^>]*>([\s\S]*?)<\/sup>/gi, '<sup>$1</sup>')
                .replace(/<\/?(?!sub|sup)[a-zA-Z][^>]*>/g, ' ')
        )
            .replace(/\s+/g, ' ')
            .trim();
    }

    tableToMarkdown(tableHtml) {
        const captionMatch = tableHtml.match(/<caption[^>]*>([\s\S]*?)<\/caption>/i);
        const caption = captionMatch ? this.cleanInlineHtml(captionMatch[1]) : '';
        const rows = [];
        const rowRegex = /<tr[^>]*>([\s\S]*?)<\/tr>/gi;
        let rowMatch;

        while ((rowMatch = rowRegex.exec(tableHtml)) !== null) {
            const cells = [];
            const cellRegex = /<t[hd]([^>]*)>([\s\S]*?)<\/t[hd]>/gi;
            let cellMatch;

            while ((cellMatch = cellRegex.exec(rowMatch[1])) !== null) {
                const attrs = cellMatch[1];
                const content = this.cleanInlineHtml(cellMatch[2]).replace(/\|/g, '\\|');
                const colspanMatch = attrs.match(/colspan=["']?(\d+)["']?/i);
                const colspan = colspanMatch ? parseInt(colspanMatch[1], 10) : 1;
                for (let i = 0; i < colspan; i++) {
                    cells.push(i === 0 ? content : '');
                }
            }

            if (cells.length) rows.push(cells);
        }

        if (!rows.length) return '';

        const header = rows[0];
        const colCount = header.length;
        const normalizeRow = (row) => `| ${Array.from({length: colCount}, (_, index) => row[index] || '').join(' | ')} |`;

        let markdown = '';
        if (caption) markdown += `\n\n${caption}\n\n`;
        markdown += `${normalizeRow(header)}\n`;
        markdown += `| ${header.map(() => '---').join(' | ')} |\n`;
        for (const row of rows.slice(1)) markdown += `${normalizeRow(row)}\n`;
        return `\n\n${markdown}\n`;
    }

    htmlToMarkdown(html) {
        html = html.replace(/<div[^>]*class=["'][^"']*equation[^"']*["'][^>]*>\s*\\begin\{equation\}([\s\S]*?)\\end\{equation\}\s*<\/div>/gi, (m, inner) => `\n\n$$\n${inner.trim()}\n$$\n\n`);
        html = html.replace(/\\begin\{equation\}([\s\S]*?)\\end\{equation\}/gi, (m, inner) => `\n\n$$\n${inner.trim()}\n$$\n\n`);
        const mathBlocks = [];
        html = html.replace(/(?<!\\)\$\$([\s\S]*?)\$\$/g, (match, content) => {
            mathBlocks.push(`$$${content}$$`);
            return `___MATH_BLOCK_${mathBlocks.length - 1}___`;
        });
        html = html.replace(/(?<!\\)\$([^$\n]+?)\$/g, (match, content) => {
            mathBlocks.push(`$${content}$`);
            return `___MATH_INLINE_${mathBlocks.length - 1}___`;
        });

        html = html.replace(/<script\b[^<]*(?:(?!<\/script>)<[^<]*)*<\/script>/gis, '');
        html = html.replace(/<style\b[^<]*(?:(?!<\/style>)<[^<]*)*<\/style>/gis, '');
        html = html.replace(/<!--[\s\S]*?-->/g, '');
        html = html.replace(/<nav\b[\s\S]*?<\/nav>/gi, '');
        html = html.replace(/<section[^>]*class=["']manuscript-section[^"']*["'][^>]*>/gi, '\n\n');
        html = html.replace(/<div[^>]*class=["']manuscript-section[^"']*["'][^>]*>/gi, '\n\n');
        html = html.replace(/<div[^>]*class=["']abstract[^"']*["'][^>]*>/gi, '\n\n');
        html = html.replace(/<\/div>/gi, '\n\n');

        html = html.replace(/<pre[^>]*>\s*<code(?: class=["']language-([^"']+)["'])?[^>]*>([\s\S]*?)<\/code>\s*<\/pre>/gi, (match, lang, code) => {
            const language = (lang || '').trim();
            const decodedCode = this.decodeEntities(code).replace(/\n+$/g, '');
            return `\n\n@@@CODEBLOCK_START:${language}@@@\n${decodedCode}\n@@@CODEBLOCK_END@@@\n\n`;
        });

        html = html.replace(/<pre[^>]*>([\s\S]*?)<\/pre>/gi, (match, content) => {
            const decoded = this.decodeEntities(content).replace(/\n+$/g, '');
            return `\n\n@@@CODEBLOCK_START:@@@\n${decoded}\n@@@CODEBLOCK_END@@@\n\n`;
        });

        html = html.replace(/<table[^>]*>[\s\S]*?<\/table>/gi, (match) => this.tableToMarkdown(match));

        html = html.replace(/<h1[^>]*>([\s\S]*?)<\/h1>/gi, '\n# $1\n\n');
        html = html.replace(/<h2[^>]*>([\s\S]*?)<\/h2>/gi, '\n## $1\n\n');
        html = html.replace(/<h3[^>]*>([\s\S]*?)<\/h3>/gi, '\n### $1\n\n');
        html = html.replace(/<h4[^>]*>([\s\S]*?)<\/h4>/gi, '\n#### $1\n\n');
        html = html.replace(/<h5[^>]*>([\s\S]*?)<\/h5>/gi, '\n##### $1\n\n');
        html = html.replace(/<h6[^>]*>([\s\S]*?)<\/h6>/gi, '\n###### $1\n\n');

        html = html.replace(/<figcaption[^>]*>([\s\S]*?)<\/figcaption>/gi, '\n\n    $1\n');
        html = html.replace(/<figure[^>]*>([\s\S]*?)<\/figure>/gi, '\n\n$1\n\n');

        html = html.replace(/<img[^>]+>/gi, (tag) => {
            const srcMatch = tag.match(/src=["']([^"']+)["']/i);
            const altMatch = tag.match(/alt=["']([^"']*)["']/i);
            const src = srcMatch ? srcMatch[1] : '';
            const alt = altMatch ? altMatch[1] : '';
            return src ? `\n![${alt}](${src})\n` : '';
        });

        html = html.replace(/<blockquote[^>]*>([\s\S]*?)<\/blockquote>/gi, '\n> $1\n\n');
        html = html.replace(/<p\b[^>]*>([\s\S]*?)<\/p>/gi, (match, content) => {
            const stripped = content.split('\n').map(line => line.trim()).join(' ').trim();
            return `${stripped}\n\n`;
        });

        html = html.replace(/<(strong|b)[^>]*>([\s\S]*?)<\/(strong|b)>/gi, '**$2**');
        html = html.replace(/<(em|i)[^>]*>([\s\S]*?)<\/(em|i)>/gi, '*$2*');
        html = html.replace(/<code[^>]*>([\s\S]*?)<\/code>/gi, '`$1`');

        html = html.replace(/<li[^>]*>([\s\S]*?)<\/li>/gi, '- $1\n');
        html = html.replace(/<br\s*\/?>/gi, '\n');
        html = html.replace(/<hr\s*\/?>/gi, '\n---\n');

        html = html.replace(/<sub[^>]*>([\s\S]*?)<\/sub>/gi, '<sub>$1</sub>');
        html = html.replace(/<sup[^>]*>([\s\S]*?)<\/sup>/gi, '<sup>$1</sup>');
        html = html.replace(/<\/?(?!sub|sup)[a-zA-Z][^>]*>/g, '');
        html = this.decodeEntities(html);

        html = html.replace(/___MATH_BLOCK_(\d+)___/g, (match, index) => this.decodeEntities(mathBlocks[parseInt(index)]));
        html = html.replace(/___MATH_INLINE_(\d+)___/g, (match, index) => this.decodeEntities(mathBlocks[parseInt(index)]));
        html = html.split('\n').map((line) => {
            if (/^\s*\|.*\|\s*$/.test(line)) {
                return line.replace(/(?<!\\)\$([^$\n]+?)\$/g, (m, inner) => '$' + inner.replace(/(?<!\\)\|/g, '\\vert ') + '$');
            }
            return line;
        }).join('\n');

        html = html.replace(/@@@CODEBLOCK_START:([^@]*)@@@[\r\n]+([\s\S]*?)[\r\n]+@@@CODEBLOCK_END@@@/g, (match, lang, code) => {
            const language = lang.trim();
            return `\n\n\`\`\`${language}\n${code}\n\`\`\`\n\n`;
        });

        let inFence = false;
        html = html.split('\n').map((line) => {
            if (line.trimStart().startsWith('```')) inFence = !inFence;
            return inFence ? line : line.replace(/^\s+/, '');
        }).join('\n');
        return html.replace(/\n{3,}/g, '\n\n').trim();
    }

    async convertSiteToMarkdown() {
        console.log('🔄 Converting HTML site to markdown (TEP-LENS)...');
        try {
            const manifestPath = path.join(__dirname, 'manifest.json');
            if (!fs.existsSync(manifestPath)) throw new Error('manifest.json not found.');
            const manifest = JSON.parse(fs.readFileSync(manifestPath, 'utf8'));
            const sections = manifest.sections.sort((a, b) => a.order - b.order);

            const citationPath = path.join(__dirname, '..', 'CITATION.cff');
            let author = 'Matthew Lukin Smawfield';
            let version = 'v0.4 (Lisboa)';
            let dateReleased = '2026-06-10';
            let doi = '';

            if (fs.existsSync(citationPath)) {
                const citationData = yaml.load(fs.readFileSync(citationPath, 'utf8'));
                if (citationData.authors && citationData.authors[0]) {
                    const firstAuthor = citationData.authors[0];
                    author = `${firstAuthor['given-names']} ${firstAuthor['family-names']}`;
                }
                version = citationData.version || version;
                const rawDate = citationData['date-released'] || dateReleased;
                const dateObj = new Date(rawDate);
                dateReleased = dateObj.toLocaleDateString('en-GB', {
                    day: 'numeric',
                    month: 'long',
                    year: 'numeric',
                });
                doi = citationData.doi || '';
            }

            let allHtml = '';
            for (const section of sections) {
                const componentPath = path.join(__dirname, 'components', section.file);
                if (fs.existsSync(componentPath)) {
                    const html = fs.readFileSync(componentPath, 'utf8');
                    allHtml += `\n<!-- SECTION: ${section.title} -->\n${html}\n`;
                    console.log(`  ✓ ${section.file} (${(html.length / 1024).toFixed(1)} KB)`);
                } else {
                    console.warn(`  ⚠ Missing: ${section.file}`);
                }
            }

            console.log(`  Total HTML: ${(allHtml.length / 1024).toFixed(1)} KB`);
            const markdown = this.htmlToMarkdown(allHtml);

            const title = manifest.title || 'Untitled';
            const lastUpdated = manifest.last_updated
                || (manifest.date ? new Date(manifest.date).toLocaleDateString('en-GB', { day: 'numeric', month: 'long', year: 'numeric' }) : '');
            const header = `# ${title}
**${author}**
Version: ${version}
First published: ${dateReleased}${lastUpdated ? `\nLast updated: ${lastUpdated}` : ''}${doi ? `\nDOI: ${doi}` : ''}

---

`;
            const finalMarkdown = header + markdown;
            const basename = manuscriptBasename(version);

            const rootPath = path.join(__dirname, '..', `${basename}.md`);
            const rootMarkdown = this.rewriteMarkdownAssetPaths(finalMarkdown, 'results/figures');
            fs.writeFileSync(rootPath, rootMarkdown, 'utf8');
            console.log(`✅ Markdown saved to: ${rootPath} (${(rootMarkdown.length / 1024).toFixed(1)} KB)`);

            // Keep the shared collection archive (../manuscripts/) in sync
            try {
                const sharedArchiveDir = path.join(__dirname, '..', '..', 'manuscripts');
                if (fs.existsSync(sharedArchiveDir)) {
                    const archiveName = path.basename(rootPath);
                    const paperPrefix = archiveName.split('-')[0];
                    for (const staleFile of fs.readdirSync(sharedArchiveDir)) {
                        if (staleFile !== archiveName && staleFile.endsWith('.md') && staleFile.startsWith(`${paperPrefix}-TEP`)) {
                            fs.rmSync(path.join(sharedArchiveDir, staleFile));
                        }
                    }
                    fs.copyFileSync(rootPath, path.join(sharedArchiveDir, archiveName));
                    console.log(`📄 Copied to shared archive: manuscripts/${archiveName}`);
                }
            } catch (archiveError) {
                console.warn(`⚠️  Could not update shared manuscripts archive: ${archiveError.message}`);
            }

            const manuscriptsDir = path.join(__dirname, '..', 'manuscripts');
            if (!fs.existsSync(manuscriptsDir)) {
                fs.mkdirSync(manuscriptsDir, { recursive: true });
            }
            const manuscriptsPath = path.join(manuscriptsDir, `${basename}.md`);
            const manuscriptsMarkdown = this.rewriteMarkdownAssetPaths(finalMarkdown, '../results/figures');
            fs.writeFileSync(manuscriptsPath, manuscriptsMarkdown, 'utf8');
            console.log(`✅ Markdown copied to: ${manuscriptsPath}`);
        } catch (error) {
            console.error('❌ Markdown conversion failed:', error.message);
            process.exitCode = 1;
        }
    }
}

if (require.main === module) {
    const c = new HTMLToMarkdownConverter();
    c.convertSiteToMarkdown();
}
module.exports = { HTMLToMarkdownConverter, manuscriptBasename };
