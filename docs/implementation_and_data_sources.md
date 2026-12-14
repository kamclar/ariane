# Implementace kritérií, klasifikace a datové zdroje ARIANE

## 1. Rozsah aplikace

ARIANE provádí první automatizovaný průchod pravidly ClinGen ENIGMA BRCA1/2 VCEP v1.2 pro geny BRCA1 a BRCA2.

Použité referenční transkripty:

| Gen | RefSeq | Ensembl pro předpočítaná data |
| --- | --- | --- |
| BRCA1 | `NM_007294.4` | `ENST00000357654.9` |
| BRCA2 | `NM_000059.4` | `ENST00000380152.8` |

### 1.1 Verzovaný registr genů a VCEP politik

Autoritativní runtime konfigurace je v
`backend/data/gene_policy_manifest.json`. Její metadata a SHA-256 jsou v
`backend/data/gene_policy_manifest.metadata.json`. Aplikace při startu odmítne
chybějící pole, neplatné pořadí prahů, neznámou politiku, neaktivní konfiguraci
nebo rozdílný checksum.

Manifest pro každý aktivní gen obsahuje:

- referenční transkript a protein,
- identifikaci a verzi VCEP specifikace,
- runtime policy ID,
- genově specifické prahy BayesDel_noAF a PVS1 NMD hranici,
- funkční domény,
- úplný seznam použitelných automatických a manuálních pravidel,
- požadované datové zdroje pro jednotlivé rodiny pravidel.

Sdílená VCEP politika obsahuje také verzovaný seznam původních ACMG/AMP použití,
která specifikace označuje jako `Do not use`. Každá položka má kód, krátký důvod
a část zdrojového dokumentu. Tento seznam se nesmí zaměňovat s kritériem, které
je pouze nesplněné nebo nepoužitelné pro konkrétní variantu. Seznam `Do not use`
je vlastnost VCEP politiky, nikoliv výsledek klasifikace jedné varianty.

Výsledek klasifikace má samostatná pole pro aplikovaná kritéria, kritéria
vyloučená výjimkou a kritéria explicitně označená jako `not_applicable` ve
variantově specifické rozhodovací cestě. Rozhraní zobrazuje poslední skupinu
v rozbalovacím řádku `Not applicable to this variant`. Pouhá absence kódu ve
výsledku se na `not_applicable` nepřevádí. Nesplněný práh, nedostupný zdroj,
nejednoznačná evidence a výjimkou vyloučené kritérium zůstávají odlišné stavy.
Prvními automaticky zveřejněnými případy jsou PVS1 označené jako N/A přímo v
ENIGMA Table 4 a PM2, jehož nepoužitelnost pro daný typ alely určuje aktivní
VCEP politika.

Sdílená část VCEP politiky obsahuje prahy SpliceAI, PP4, BP5, BA1, BS1, PM2 a
hranice bodové klasifikace pro mixed evidence. Python neobsahuje náhradní
BayesDel prahy pro neznámý gen. Gen bez aktivního záznamu je odmítnut. Kritérium,
které není uvedeno v `applicable_rules`, se nezapočítá a ve výsledku se objeví
jako vyloučené s důvodem.

Zdrojové manifesty gnomAD, SpliceAI a referenčního sekvenčního balíku zůstávají
oddělené, protože popisují konkrétní datasety. Startovní kontrola ale porovnává
jejich transkripty, VCEP identitu a rozhodovací prahy s hlavním registrem.
Rozpor zastaví aplikaci. Zdrojový manifest proto nemůže tiše změnit klasifikační
politiku.

Po schválené změně politiky nebo prahů se zvýší `manifest_version` a obnoví
kontrolní metadata příkazem:

```powershell
.\venv\Scripts\python.exe scripts\update_gene_policy_manifest_metadata.py --write
```

Přidání dalšího genu začíná novým záznamem v tomto manifestu. Je nutné dodat
také referenční sekvence, zdrojové datasety a regresní případy uvedené v
`required_rule_data`. Samotné přidání symbolu nebo gnomAD intervalu gen
neaktivuje. Pokud je v panelu více různých VCEP politik, požadavek bez genu se
odmítne jako nejednoznačný.

Parser genového prefixu, seznam genů ve formuláři a validační API nejsou omezené
regexem na BRCA1/2. Čtou seznam aktivních genů z registru. Každá politika má
navíc povinný `implementation_profile`. Produkční DAG přijme pouze profil, pro
který existuje explicitní implementace. Nový VCEP profil proto nemůže omylem
použít ENIGMA BRCA pravidla. Chybějící implementace ukončí požadavek chybou.

Genový záznam obsahuje také kontrolní variantu pro startup validaci HGVS,
genově specifické odkazy na VCEP specifikaci, PVS1 decision assets a popisy
funkčních domén. Tyto hodnoty již nejsou větvené podle názvu genu v Pythonu.
Názvy BRCA zůstávají pouze u zdrojů, které jsou skutečně BRCA specifické,
například ENIGMA Tables 4/9, ST7, founder varianty a exonové CNV. Takový dataset
se pro jiný gen nesmí použít bez odpovídajícího provideru a validace provenance.

Automatický výsledek není úplnou expertní klasifikací. Kritéria PS4, PM3, PP1, BS2 a BS4 vyžadují klinická, rodinná nebo literární data a automaticky se nepřidávají. Aplikace pro ně podporuje oddělenou strukturovanou manuální revizi. Uživatel zadává podklady, ale nemůže zvolit sílu kritéria. Backend ji vždy odvodí z prahů ENIGMA BRCA1/2 VCEP v1.2. Nenulové `override_strength` API výslovně odmítá a podprahové podklady nezískají kritérium ani body.

Rozhraní manuální revize seskupuje formuláře podle rodiny evidence a zvýrazňuje
pouze takové doporučené revize, pro které klasifikační backend vrátil explicitní
variantově specifický review signál. Objektivní údaje se předvyplňují z výsledku
klasifikace a z připnutých zdrojů. Odborná potvrzení, například nezávislost
kohort, kalibrace testu nebo shoda splice události, zůstávají prázdná.

Stav `Not started`, `Needs information` nebo `Ready` vrací endpoint
`/api/manual-evidence/status`. Používá stejné backendové funkce pro prahy a
povinné stipulace jako finální manuální vyhodnocení. Frontend neobsahuje vlastní
seznam klinických podmínek ani výpočet síly. Endpoint slouží pouze jako průběžná
kontrola formuláře a nepřiděluje kritérium ani body.

Dokončený pracovní výsledek lze uložit přes autentizované API
`/api/review-records`. Backend před uložením manuální DAG znovu spustí a ověří,
že kontext varianty i automatická kritéria odpovídají přiloženému Module 1
výsledku. Prohlížeč tedy nemůže uložit vlastní podvrženou třídu jako výsledek
backendu.

Záznamy jsou pouze přidávány. Uložení vytvoří stav `draft`; schválení vytvoří
novou verzi `approved` s odkazem na původní draft. Starší řádek se nemění.
Součástí jsou SHA-256 otisky Module 1 výsledku, manuální evidence, amended
výsledku a celého obsahového svazku. Databáze `review_records.sqlite3` je v
`ARIANE_RUNTIME_DATA_DIR`, na Railway ve svazku
`${RAILWAY_VOLUME_MOUNT_PATH}/ariane-runtime-data` a lokálně v `.runtime-data/`.
Nejde o cache a soubor se nesmí verzovat v Gitu.

Beta provoz chrání toto API stejným Basic Auth účtem jako administrátorský audit
a ukládá zvlášť autentizovaný účet, jméno hodnotitele a profesní roli. Pro
laboratorní produkci je stále potřeba napojení na institucionální identity,
role a retenční politiku. Formuláře upozorňují, že do poznámek nepatří přímé
identifikátory pacientů.

Manuální vyhodnocení kontroluje také povinné stipulace CSpec v1.2. PS4 vyžaduje shodu země a etnicity případů a kontrol. PM3 a BS2 vyžadují ověření, že koexistující P/LP varianta byla klasifikována podle VCEP specifications. PM3 navíc vyžaduje potvrzení, že hodnocená varianta nesplňuje benigní populační kritérium. PP1 Very Strong vyžaduje zaznamenaný predikovaný nebo experimentálně prokázaný účinek na protein nebo mRNA sestřih. Pokud poslední podmínka chybí, LR nejméně 350 vede nejvýše k PP1 Strong.

Produkční klasifikace je v `backend/classification_dag/`. Automatický výpočet
spouští `runtime.py` a jednotlivé rodiny pravidel jsou v podbalíku `nodes/`.
Sdílená ENIGMA kombinační politika je v `backend/policy/classification.py`.
Starý sekvenční klasifikátor a
kompatibilní re-export `classification_dag/native.py` byly odstraněny. V aplikaci
i testech existuje jediná implementace klasifikační logiky, tedy DAG.

Kompoziční kořen `backend/main.py` sestaví klasifikační transport
`backend/api/classification.py` a aplikační službu
`backend/services/variant_classification_service.py`. Tato služba sdílí mezi
jednotlivou a batch routou cache, měření, policy metadata, usage a omezenou
souběžnost. Transport ponechává pouze HTTP autentizaci, kvóty, cookies, hlavičky,
převod chyb a zápis auditních událostí. Normalizaci, sestavení vstupu provider DAGu,
paralelní získání evidence, diagnostiku a fail-closed zpracování řídí
`backend/services/evidence_orchestration.py`. Veřejný Pydantic výsledek sestavuje
oddělený `backend/services/classification_presentation.py`. Prezentační služba
nesmí přidávat, potlačovat ani měnit sílu kritérií.

Další HTTP skupiny jsou v `backend/api/manual.py`, `backend/api/system.py`,
`backend/api/review.py` a `backend/api/admin.py`. Datové kontrakty používané
transportem, službami a cache jsou rozdělené podle workflow v
`backend/contracts/`. Cesty k referenčním datům jsou v
`backend/reference_data/paths.py`, genová politika v `backend/policy/` a měnitelná
provozní data v `backend/infrastructure/`. Kořen `backend/` obsahuje pouze vstupní
body aplikace a verzi.

`backend/bootstrap.py` vytvoří jednu instanci `DataHealthRegistry` a předá ji
konkrétním lookupům a orchestration službě. Selhání zdroje se proto neukládá do
skrytého modulového slovníku. Stejný registr poskytuje data health endpointu i
varování připojená ke klasifikaci.

Společné `/api` a `/ui-api` routy používají `backend/api/routing.py`. Každý
handler je registrován jednou. Helper pevně nastaví API klíč pro programovou
cestu, podepsanou session cookie pro webovou cestu a skryje pouze webovou kopii
z OpenAPI. Middleware, error handlery, auditní logger a browser shell mají
samostatné moduly v `backend/api/`; `backend/main.py` je pouze propojuje.

Podpůrný kód je rozdělen podle odpovědnosti. `backend/criteria/` obsahuje
vyhodnocení jednotlivých kritérií a pravidla pro jejich vzájemné interakce.
`backend/domain/` obsahuje čisté datové kontrakty a strukturu auditní rozhodovací
cesty. `backend/policy/` obsahuje genovou, kombinační a SpliceAI politiku, kterou
sdílejí DAG, lookupy, kritéria i odborná revize. Tyto dvě spodní vrstvy neimportují
žádnou aplikační vrstvu.
`backend/reference_data/` načítá a kontroluje připnuté tabulky, registry a lokální
snapshoty. `backend/review/` rozděluje odbornou revizi na definice formulářů,
odvození síly, kontrolu úplnosti a sestavení amended working classification.
`backend/presentation/` řadí a vysvětluje hotový výsledek, ale nemění body.
`backend/variant_processing/` zajišťuje HGVS, lokální sekvence, kontrolu reference
a určení typu varianty. Normalizace probíhá před vytvořením `EvidenceBundle` a
smí používat pouze checksumované lokální mapy a normalizační snapshoty z
`backend/reference_data/`. Nevolá živé lookupy a nezískává klasifikační
evidenci. Obecný balík `backend/modules/` se nepoužívá.

## 2. Zpracování vstupu

### 2.1 Normalizace vstupu a HGVS

Uživatel zadává gen a jednu variantu. Vstupní normalizační vrstva
`backend/variant_processing/variant_input.py` přijímá:

- referenční transkriptovou notaci, například `c.303T>G`,
- notaci s accession prefixem, například `NM_007294.4:c.303T>G`,
- běžné kopírované varianty s oddělovací dvojtečkou nebo genovým prefixem,
  například `:c.303T>G`, `BRCA1:c.303T>G`, `BRCA1 c.303T>G` nebo
  `BRCA1 NM_007294.4:c.303T>G`,
- kombinovanou starší formu s `p.` následkem,
- genomickou variantu ve tvaru `chr17:43099813:C>T`, `17:43099813 C>T`
  nebo `17-43099813-C-T`.

Vstupní parser toleruje rozdíly, které nemění význam varianty. `NM`/`nm`,
`c.`/`C.`, `p.`/`P.`, nukleotidové symboly a operace `del`, `dup`, `ins`,
`delins` a `inv` mohou být zadány bez ohledu na velikost písmen. Mezery a
tabulátory jsou povoleny kolem dvojtečky a mezi `c.` a `p.` částí. Kombinovaná
notace může oddělit `c.` a `p.` část mezerou nebo lomítkem. Výstup se vždy vrací
v jednotném kanonickém formátu.

Pro genomickou variantu je povinná sestava `GRCh37` nebo `GRCh38`. Aplikace ji
neodhaduje. Genomický vstup se hledá v obousměrném indexu vytvořeném z
verzovaného coding SNV snapshotu a normalizovaného indel snapshotu. Jedna
jednoznačná shoda vrátí kanonickou `c.` notaci, třípísmennou `p.` notaci,
referenční transkript a zdroj normalizace. Nulová nebo víceznačná shoda ukončí
požadavek před klasifikací.

Po jednoznačném převodu genomické alely na `c.` notaci se `p.` následek vždy
znovu odvodí stejným sekvenčním HGVS enginem jako u přímého `c.` vstupu.
Protein uložený v souřadnicovém snapshotu slouží jen jako nezávislá kontrola.

#### Důležité omezení genomických vstupů

Transkriptové a genomické vstupy zatím nejsou zpracovány stejně obecně.
Přesný `c.` vstup pro podporovaný transkript může HGVS engine ověřit a převést
na `p.` přímo z lokální referenční sekvence, i když daná varianta není ve
snapshotu. Genomický vstup `g.` nebo `chr:pos:REF>ALT` se naproti tomu zatím
nejprve hledá v lokálním reverse indexu coding SNV a známých indelů. Varianta,
která v tomto indexu není, se odmítne, přestože by její následné `c. → p.`
zpracování engine zvládl.

Současný referenční balík proto deklaruje pouze schopnost
`reference_transcript_c_to_p`. cdot záznamy pro GRCh38 v balíku slouží HGVS
provideru, ale samy nezapínají obecný převod `g. → c.`. Balík neobsahuje lokální
genomovou FASTA ani úplnou produkční vrstvu pro obecné mapování GRCh37 a GRCh38.
Po úspěšném snapshotovém převodu na `c.` už obě vstupní cesty používají stejný
HGVS engine a stejný výpočet proteinového následku.

Budoucí sjednocení vyžaduje samostatnou vrstvu B s lokální genomovou sekvencí,
zarovnáními pro obě sestavy, validací gapped alignmentů, HGVS normalizací alely
a testy jednoznačnosti. Do té doby nelze rozsah podpory genomických vstupů
prezentovat jako ekvivalentní přímému `c.` vstupu.

Povolené transkripty jsou kontrolovány proti zvolenému genu. Aktuální registr
obsahuje `BRCA1: NM_007294.4` a `BRCA2: NM_000059.4`. Přidání dalšího genu
vyžaduje deklarovaný referenční transkript, protein a validovaný referenční balík,
nikoli ruční slovník jednotlivých variant.

Pokud uživatel uvede accession, verze je povinná a musí přesně odpovídat
schválenému transkriptu. `NM_007294` ani `NM_007294.3` se tiše nepřevádějí na
`NM_007294.4`. U holého `c.` vstupu je schválený transkript doplněn podle genu a
je vždy viditelně uveden ve výsledku. Tím zůstává implicitní transkript
auditovatelný a stará souřadnicová soustava nemůže projít jako jiná varianta bez
upozornění.

Samostatné API `POST /api/normalize` používá stejnou vrstvu jako klasifikační
endpoint. Vrací zadanou notaci, kanonickou `c.` a `p.` notaci, transkript,
sestavu a zdroj. Klasifikace proto normalizaci nemůže obejít.

#### Rozsah přijímaných zkrácených a alternativních zápisů

Formátová normalizace `c.` notace je obecná. Odstraňuje nadbytečné mezery,
sjednocuje `C.` na `c.`, převádí nukleotidy na velká písmena a operace `del`,
`dup`, `ins`, `delins` a `inv` na malá písmena. Přijme tedy například
`C. 5266 DUP c` jako `c.5266dupC`. Předpona transkriptu může být zapsána jako
`NM_...` i `nm_...`; mezery a tabulátory kolem dvojtečky jsou tolerovány.

U indelů engine parsuje zápis s uvedenou sekvencí i bez ní a ověří tvrzení proti
úplné sekvenci referenčního transkriptu. Například `c.5266dupC` a `c.5266dup`
kanonizuje na `c.5266dup`; `c.2102delA` a `c.2102del` kanonizuje na
`c.2102del`. Nesprávný suffix se odmítne jako neshoda reference. Toto chování
není omezeno na varianty uvedené v indelové mapě.

Podporované vstupy jsou tedy rozděleny takto:

| Vstupní odchylka | Zpracování |
| --- | --- |
| velikost písmen, mezery a tabulátory | obecná normalizace |
| úvodní `:` před `c.` | odstranění oddělovače |
| prefix genu, například `BRCA1:c.` nebo `BRCA1 c.` | prefix je autoritativní a formulář i backend přepnou na uvedený gen |
| podporovaný transkript `NM_007294.4` nebo `NM_000059.4` | určí BRCA1 nebo BRCA2 a musí mít správnou verzi |
| `c.` a `p.` oddělené mezerou nebo `/` | obecná normalizace |
| indel s uvedenou nebo vynechanou sekvencí | HGVS normalizace a ověření proti sekvenci |
| nesprávný suffix nebo neplatný indel | odmítnutí s důvodem před klasifikací |
| samotná `p.` notace bez `c.` nebo genomické souřadnice | nepodporováno, protože nemusí jednoznačně určit DNA variantu |

Parser nehledá první výskyt `c.` uvnitř libovolného textu. Pokud vstup výslovně
obsahuje `BRCA1`, `BRCA2` nebo podporovaný referenční transkript, tato informace
má přednost před aktuálním výběrem ve formuláři. Holá `c.` notace gen nemění.
Vzájemně rozporná kombinace, například `BRCA1 NM_000059.4:c.3703C>T`, neznámý
prefix nebo nesprávná verze transkriptu se odmítne s vysvětlením.

### 2.2 Kontrola referenční alely

Každá SNV prochází před klasifikací kontrolou referenční báze. Kontrola používá lokální verzovaná data, nikoli ruční seznam variant.

Zdroje kontroly:

1. coding SNV snapshot pro kódující pozice,
2. intronická souřadnicová mapa pro podporované intronické pozice,
3. checksumovaný transkriptový FASTA a exonové alignmenty GRCh37 a GRCh38 pro
   přesné 5' UTR a 3' UTR SNV.

Příklad:

| Vstup | Výsledek kontroly |
| --- | --- |
| `BRCA1 c.181T>G` | přijato, reference na `c.181` je `T` |
| `BRCA1 c.181A>C` | odmítnuto, reference na `c.181` není `A` |

Neshoda reference vrací HTTP 422 a klasifikace se nespustí. Pokud nainstalovaná data neumožňují referenci ověřit, aplikace postup ukončí místo tichého pokračování.

Implementace je v `backend/variant_processing/reference_validation.py`.

### 2.3 Odvození a kontrola proteinového následku

Proteinový následek se za běhu počítá ze sekvence schváleného referenčního
transkriptu. Primárním enginem je `biocommons.hgvs==1.5.7`, providerem
`cdot==0.2.30` `JSONDataProvider` a zdrojem sekvencí je lokální
checksumovaný panelový balík. Kód je v `backend/variant_processing/hgvs_engine.py`,
`backend/variant_processing/hgvs_provider.py` a `backend/variant_processing/panel_seqfetcher.py`.

Pro přesně popsané coding SNV, delece, duplikace, inserce a delins engine:

1. parsuje variantu na přesném accession s verzí,
2. ověří uvedenou referenční sekvenci,
3. použije HGVS pravidlo posunu k 3' konci, včetně variant přes hranice exonů,
4. mapuje změněnou transkriptovou sekvenci na schválený RefSeq protein,
5. vrátí kanonickou `c.` a třípísmennou `p.` notaci.

Tím se zpracují i varianty, které nejsou ve snapshotu. Například
`BRCA1 c.2102delA` i `c.2102del` vracejí `c.2102del
p.(Lys701SerfsTer2)`. Zadaný suffix se přijme pouze tehdy, pokud odpovídá
referenční sekvenci. Není k tomu ruční slovník variant.

Čistě intronická varianta, UTR varianta nebo exonová CNV s nejistými breakpointy
nemá z DNA zápisu jednoznačný proteinový produkt. V takovém případě je kanonický
výstup `p.?`. Veřejný výsledek vysvětluje, že následek nelze určit z DNA notace
samotné a že může být nutná RNA, transkriptová nebo breakpointová evidence.
`p.?` není zaměněno za chybu enginu ani za tvrzení, že protein zůstane beze změny.

Uživatel může `p.` notaci dodat, ale aplikace ji nepoužívá jako zdroj pravdy.
Porovná ji se sekvenčně odvozeným výsledkem. Rozpor vrátí HTTP 422 a klasifikace
se nespustí. Pokud je sekvenční následek `p.?`, konkrétní uživatelský proteinový
následek se bez validovaného RNA nebo breakpointového zdroje nepřijme.

Coding SNV a indel snapshoty jsou nezávislá regresní kontrola, zdroj souřadnic a
externích identifikátorů. Nejsou skrytým fallbackem pro výpočet proteinového
následku. Rozpor enginu s konkrétním známým následkem ve snapshotu ukončí
požadavek jako konflikt validovaných zdrojů. ENIGMA Table 9 zůstává zdrojem
funkční a RNA evidence, nikoli normalizačním slovníkem.

Uživatel může dodat také zkrácený legacy frameshift zápis, například
`p.(Cys1225fs)`. Zkrácený zápis je přijat pouze tehdy, když původní aminokyselina
a její pozice přesně souhlasí se sekvenčně odvozeným plným následkem, například
`p.(Cys1225SerfsTer10)`. ARIANE ve výsledku vždy vrátí plný kanonický zápis.
Zápis `p.(Arg1225fs)` ani `p.(Cys1226fs)` proto pro stejnou variantu neprojde.

ARIANE přijímá také běžný starší synonymní zápis, například `p.Val1653Val`
nebo `p.(Val1653Val)`, a převádí jej na současný kanonický zápis
`p.(Val1653=)`. Pravidlo je obecné pro všechny třípísmenné aminokyselinové
kódy a použije se pouze tehdy, když je aminokyselina před a za pozicí stejná.
Skutečná substituce, například `p.Val1653Ala`, se tímto pravidlem nezmění.

Příklad:

```text
BRCA1 c.303T>G
BRCA1 p.(Tyr101Ter)
variant_type = nonsense
```

Pokud uživatel zadá `p.` notaci, která není totožná ani povoleným zkráceným
frameshift ekvivalentem odvozeného následku pro referenční transkript, aplikace
vrátí HTTP 422. Rozpor se neřeší výběrem jedné z hodnot.

### 2.4 Odvození typu varianty

Typ varianty se odvozuje z kombinace `c.` a `p.` notace. Rozlišují se zejména:

- nonsense,
- frameshift,
- coding delins zavádějící předčasný terminační kodon,
- missense,
- synonymous,
- intronic,
- canonical splice site,
- in-frame deletion, insertion a delins,
- exon deletion a duplication,
- initiation codon,
- 5' UTR a 3' UTR.

Typ varianty určuje, které větve pravidel lze použít. Nonsense varianta bez proteinového následku se nesmí tiše považovat za missense.

Rozpoznání typu není samo o sobě oprávněním vydat automatickou klasifikaci.
Produkční publikační brána povoluje pouze typy, pro které je v ARIANE dokončena
odpovídající větev ENIGMA v1.2:

- `nonsense`, `frameshift`, `ptc_delins`, `splice_site`, `initiation_codon`,
- `exon_deletion`, `exon_duplication`,
- `missense`, `synonymous`, `intronic`,
- `inframe_deletion`, `inframe_insertion`, `inframe_delins`,
- přesné jednonukleotidové substituce `5utr` a `3utr`.

UTR větev je záměrně omezená. U přesné UTR SNV se vyhodnotí populační kritéria
Appendix G a pouze přesná variantově specifická kurátorovaná evidence, například
záznam ENIGMA Table 9 nebo klinického LR registru. Samotná poloha v UTR nevytváří
patogenní ani benigní kód. Figure 1A SpliceAI a BayesDel se pro UTR nepoužijí.
UTR indely zůstávají mimo automatický rozsah a vracejí
`unsupported_utr_edit` bez klasifikace.

Typ `stop_lost` lze normalizovat a rozpoznat, ale současná implementace pro něj
nemá úplnou automatickou cestu. Výsledek proto končí chybou
`unsupported_variant_type` a nevrací třídu VUS. Specifikace v1.2 uvádí, že se
PM4 pro stop-loss nepoužívá a změna délky proteinu je součástí bioinformatického
posouzení. ARIANE proto stop-loss nepřeklápí do jiné větve odhadem.

Typy `unknown`, `delins`, `deletion` a `insertion` označují
nedostatečně určený proteinový následek. Nelze u nich bezpečně vybrat PTC,
Figure 1A ani strukturální větev. Produkční cesta vrací
`protein_consequence_unresolved` bez klasifikace. Přesné coding indely se za
běžného provozu sekvenčně převádějí na konkrétní frameshift, nonsense nebo
in-frame následek; obecné tokeny zůstávají bezpečnostním fallbackem.

Přesná DNA duplikace přes intron-exonovou hranici se od verze 1.10.20 převádí
na ekvivalentní inserci, pokud nová kopie leží uvnitř kódujícího exonu.
Úplná sekvence i shoda obou zápisů se ověřují v GRCh37 i GRCh38. Z inserce
HGVS engine spočítá proteinový následek, který vstupuje do běžných pravidel
PVS1/PTC a PM5_PTC. Původní zápis `dup` se zachová; ekvivalentní inserce,
genomové alely a délka kopie se uloží do provenience. RNA evidence není
vstupem tohoto výpočtu. Duplikace končící v intronu mohou zůstat `p.?`;
neověřený DNA interval nadále končí chybou bez klasifikace.

## 3. Automaticky vyhodnocovaná kritéria

Síla kritéria se převádí na body:

| Směr | Síla | Body |
| --- | --- | ---: |
| patogenní | Very Strong | 8 |
| patogenní | Strong | 4 |
| patogenní | Moderate | 2 |
| patogenní | Supporting | 1 |
| benigní | Very Strong | -8 |
| benigní | Strong | -4 |
| benigní | Moderate | -2 |
| benigní | Supporting | -1 |

BA1 je samostatné benigní kritérium a vede přímo ke Class 1.

Ve veřejném výsledku jsou kritéria vždy řazena ve stejném pořadí jako v
ACMG/AMP a ENIGMA přehledu: `PVS1`, `PS`, `PM`, `PP`, `BA`, `BS`, `BP`.
Číslované kódy se uvnitř skupiny řadí vzestupně. Interní kvalifikátory, například
`PM5_PTC` nebo `BS1_Supporting`, zůstávají u svého základního kritéria. Stejné
řazení používá webová tabulka, batch výsledek, CSV export a výsledek manuální
revize.

### 3.1 BA1, BS1 a PM2 Supporting

Zdroj frekvencí: lokální snapshoty gnomAD v2.1.1 exomes non-cancer a gnomAD
v3.1.2 genomes non-cancer. Coverage je samostatný verzovaný vstup: gnomAD
exomes r2.1 a genomes r3.0.1. Přesná kompatibilita v3.1.2 frekvencí s r3.0.1
coverage zůstává otevřeným metodickým bodem popsaným v části 10.2.

Populační vrstva je rozdělena v `backend/population_frequency/` podle jedné
odpovědnosti na modul:

| Modul | Odpovědnost |
| --- | --- |
| `policy.py` | vazba runtime datasetů na checksumovaný manifest a výběr genově specifické VCEP politiky |
| `snapshot_repository.py` | kontrola checksumů a explicitní načtení frekvenčního a coverage snapshotu |
| `coverage.py` | výpočet pokrytí referenčního rozsahu a coverage QC |
| `lookup.py` | čtení AC, AN, FAF95, populačního kontextu a coverage z předaného repository |
| `service.py` | aplikační vlastnictví aktuálního repository, atomický reload a připojení founder evidence |
| `criteria.py` | čisté rozhodnutí BA1, BS1 a PM2 bez čtení souborů, globálních cache nebo volání lookupů |

Snapshoty se nenačítají jako vedlejší efekt importu. `backend/main.py` vytvoří při
startu jediný `PopulationFrequencyService`, předá jeho metodu gnomAD provideru
DAGu a při administrativním reloadu atomicky vymění celé neměnné repository.
Rozpracovaný požadavek tak vždy čte jednu konzistentní verzi frekvenčních i
coverage dat.

Founder výjimka je evidence provideru, ne skrytý lookup uvnitř pravidla.
Provider ji získá pro normalizovanou identitu varianty a vloží ji do gnomAD
evidence. `criteria.py` z této evidence rozhodne, zda BA1 nebo BS1 použít,
vyloučit, nebo při nedostupné kontrole skončit bez kritéria. Chybějící founder
výsledek se nikdy neinterpretuje jako negativní nález.

Pro BA1 a BS1 se používá výhradně nejvyšší non-cancer FAF95 v populacích AFR,
AMR, EAS, NFE a SAS. `popmax_AF` a běžné `AF` jsou pouze doplňující údaje.
Chybějící FAF95 se jimi nenahrazuje a uživatel dostane vysvětlení, proč BA1/BS1
nebylo možné vyhodnotit.

Těchto pět skupin odpovídá outbred non-founder populacím uvedeným v ENIGMA
v1.2 Appendix G: Non-Finnish European, African, Latino, East Asian a South
Asian. V2 skupiny ASJ a FIN a v3 skupiny AMI, ASJ a FIN jsou founder populační
kontext. MID a OTH nejsou součástí ENIGMA scoring setu, ale ARIANE je
neoznačuje automaticky za founder populace. AF, AC, AN a FAF95 všech těchto
vyloučených skupin se uchovávají a zobrazují v rozbalovací části `gnomAD
population frequency policy`. Nikdy nevstupují do maxima pro BA1/BS1.

Pro PM2 se přítomnost kontroluje pouze v pěti ENIGMA non-founder populacích.
Záznam přítomný pouze ve founder nebo jiné vyloučené populační skupině není
považován za přítomnost v outbred populaci. Jeho existence a hodnoty zůstávají
ve výsledném auditu. Pokud je záznam gnomAD filtrován, nelze z něj naopak
odvodit nepřítomnost a PM2 se nepoužije.

Před použitím BA1 nebo BS1 se kontroluje také filtr zdrojového záznamu a výjimka
pro známé patogenní founder varianty. Záznam, který neprošel filtrem gnomAD, se
pro BA1/BS1 nepoužije. Founder výjimka používá povinný verzovaný soubor
`backend/data/brca_pathogenic_founder_variants.json`. Obsahuje osm BRCA1/2
variant doložených v NCBI GeneReviews Table 6 nebo přímo záznamem ENIGMA
expert panelu pro BRCA1 c.181T>G. Každý záznam má zdroj, kontext, kanonickou
c. notaci a aliasy. Metadata obsahují checksum záznamů a checksumy zdrojových
stránek při sestavení. Poškozený nebo chybějící soubor nezpůsobí použití
BA1/BS1 bez kontroly. Kritérium se nepoužije a důvod se zobrazí uživateli.
Pokud varianta splní frekvenční práh a současně podléhá founder výjimce, ARIANE
vrátí splněný kód ve zvláštním poli `excluded_criteria`. Ve webovém výsledku je
odděleně uvedena dosažená síla, nula započtených bodů a konkrétní důvod
vyloučení. Taková položka se nikdy nepřenáší do `criteria`, součtu bodů ani
klasifikace. Například u `BRCA1 c.181T>G` se může zobrazit splněný práh
`BS1_Supporting`, ale BS1 se podle ENIGMA v1.2 nepoužije, protože jde o dobře
doloženou patogenní founder variantu.
Aktuální obsah lze znovu ověřit proti zdrojům příkazem
`python scripts/build_brca_founder_snapshot.py --check`. Builder vybírá sedm
řádků podle explicitního označení `Founder variant` v GeneReviews a samostatně
ověřuje BRCA1 c.181T>G proti záznamu ClinVar s klasifikací ENIGMA expert panelu.
ENIGMA v1.2 neposkytuje úplný strojově čitelný seznam všech founder variant na
světě. Snapshot je proto explicitní provozní seznam doložených výjimek, ne
odhad podle frekvence nebo původu populace. Novou výjimku lze přidat jen se
zdrojovým záznamem a novým checksumem.

| Kritérium | Podmínka |
| --- | --- |
| BA1 | frekvence nad 0,001 a průměrná hloubka alespoň 20 |
| BS1 Strong | frekvence nad 0,0001 a nejvýše 0,001, hloubka alespoň 20 |
| BS1 Supporting | frekvence nad 0,00002 a nejvýše 0,0001, hloubka alespoň 20 |
| PM2 Supporting | nepřítomnost v požadovaných non-cancer datasetech a průměrná hloubka alespoň 25 |

Jediné pozorování varianty v outbred populaci není podle ENIGMA informativní.
ARIANE v takovém případě nepoužije BA1, BS1 ani PM2. Pro BA1 nebo BS1 jsou
požadována alespoň dvě outbred pozorování v datasetu, který poskytl skórované
FAF95. Počet pozorování se bere z populačních AC, neodhaduje se z AF.

PM2 se nepoužívá pro malé indely do 50 bp; běžný gnomAD short-variant lookup se
však dokončí, aby populační evidence nezůstala nevyhodnocená. Table 1 vylučuje
z malé variantové větve inserce, delece a delins. Malou duplikaci ARIANE pro
tento účel konzervativně interpretuje jako insertion-type alelu; nejde o tvrzení,
že Table 1 duplikace výslovně jmenuje. Appendix G dovoluje strukturální PM2 až
pro alely nad 50 bp. Velikost se určuje
ze strukturovaně parsované `c.` HGVS: u delece a duplikace z celého referenčního
intervalu, u inserce z explicitně uvedené vložené sekvence. Přesný intronický
interval se změří, pokud oba endpointy sdílejí jeden HGVS anchor, například
`c.317-19_317-12del`. Velikost může potvrdit také explicitně uvedená odstraněná
nebo duplikovaná sekvence; rozpor její délky s endpointy klasifikaci zastaví.
U delins se uchovává délka
odstraněné i vložené sekvence samostatně. Pokud se liší, ARIANE bez výslovné
metodické definice nevymýšlí jednu společnou velikost. Neurčité breakpointy,
symbolická délka a takový delins se nepovažují za malý indel.
Takový výsledek zůstane nedostupný, dokud jej nerozhodne strukturální provider.
PTC vytvářející malý indel, například `BRCA1 c.5533_5534insG p.(Tyr1845Ter)`,
proto může vstoupit do PVS1/PM5 PTC větve, ale nesmí získat PM2.

Appendix G dovoluje PM2 Supporting pro větší inserce, delece a indely nad 50 bp,
pokud jsou nepřítomné ve vhodném datasetu, prošly kontrolou kvality a byly
porovnány zahrnuté exony. Exonové CNV s neurčitými breakpointy se proto
nehledají jako přesné VCF ID. Obecná větev nejprve určí exon z Table 4, načte
jeho reprodukovatelně odvozený GRCh37 interval a v úplném verzovaném gnomAD-SV
datasetu hledá deleci zahrnující celý kódující interval exonu. Manifest
neobsahuje žádné konkrétní varianty ani předem přidělená kritéria.
Chybějící záznam bez odpovídajícího detekčního rozsahu nebo QC není důkazem
nepřítomnosti. Fixture ani neúplná cache nemůže vytvořit frekvenční kritérium.
Běžná gnomAD SNV/short-indel větev velký indel nikdy neskóruje. Současný
checksumovaný strukturální provider umí automaticky uzavřít Appendix G pouze
pro úplné exonové delece. Ostatní indely nad 50 bp a indely s neurčitelnou
velikostí proto vracejí PM2 jako nedostupné, nikoliv jako N/A ani jako splněné.

Velké exonové duplikace mají explicitní výsledek `PM2 not met`. ENIGMA u
kurátorované velké duplikace BRCA1 PM2 Supporting nepoužila, přestože varianta
nebyla v gnomAD pozorována, protože záchyt tohoto typu varianty je suboptimální.
ARIANE proto absenci duplikace v populační databázi neinterpretuje jako PM2.
Toto rozhodnutí se netýká samostatné Table 4 větve pro PVS1 a PM5 PTC.

ENIGMA v1.2 požaduje průměrnou hloubku v oblasti varianty, ale neurčuje počet
okolních bází. ARIANE proto nepoužívá vlastní pevné okno ±N bp. Oblast je
definována jako úplný genomový rozsah referenční alely varianty. U SNV jde o
jednu bázi, u vícenukleotidové substituce o všechny báze `REF`. Hloubka je
aritmetický průměr per-position hodnot. Chybí-li jediná pozice rozsahu, pokrytí
není prokázáno a PM2 se nepoužije. Ve výsledných datech jsou uloženy hranice
rozsahu, očekávaný a dostupný počet pozic a použité klíče coverage snapshotu.

### 3.2 PVS1 a PM5 PTC

Zdroj: ENIGMA Specifications Table 4 v1.2.

PVS1 se vyhodnocuje pro:

- nonsense varianty,
- frameshift varianty,
- vybrané splice-site varianty,
- exonové delece,
- exonové duplikace.

Table 4 obsahuje pravidla pro jednotlivé exony, kritické C-terminální hranice, splice varianty a exonové přestavby. Výsledná síla může být Very Strong, Strong, Moderate, Supporting nebo N/A.

NMD větev v zobrazovaném rozhodovacím grafu se určí pouze tehdy, když lze z
normalizovaného proteinového následku určit polohu predikovaného terminačního
kodonu. Poloha nukleotidové změny se jako náhrada nepoužívá. Pokud poloha
terminačního kodonu není dostupná, ARIANE větev NMD nezobrazí a uvede důvod u
kritéria. Mimo kritickou C-terminální větev se PVS1 a PM5 PTC převzaté z Table 4
tím nemění. V kritické větvi je poloha stop kodonu součástí samotného rozhodnutí
a její chybění může vyžadovat odbornou revizi.

U splice variant se PVS1 nepřidává pouze podle vzdálenosti od exonu. Varianta musí mít odpovídající pravidlo v Table 4. Pokud Table 4 uvádí pro přesnou alelu konečný kód označený `(RNA)`, ARIANE použije přímo tento VCEP výsledek včetně síly nebo N/A. U alel bez takového konečného kódu se RNA větev automaticky použije jen při přesné shodě s úplnou ENIGMA Supplementary Table 2 a při jednoznačném průchodu pravidly Appendix E. Ostatní RNA větve zůstávají bez bodů a jsou označeny k odborné revizi.

U iniciačního kodonu se automatické PVS1 nepoužívá. Aplikace vytvoří doporučení pro strukturovanou revizi podle iniciačního flowchartu.

PVS1 a PM5 PTC se vždy přebírají ze stejného vybraného řádku Table 4. U
frameshiftu určuje Appendix D sílu PM5 podle exonu, ve kterém leží nukleotidová
změna, i když se nový terminační kodon nachází v pozdějším exonu. Proteinový
následek a pozice nového stop kodonu se nadále přesně počítají a zobrazují, ale
nepoužívají se k nezávislému přepnutí PM5 do jiného řádku Table 4.

Poznámka ke zdroji: stručný Readme v souboru Table 4 popisuje exon terminačního
kodonu, zatímco podrobný Appendix D na straně 27 výslovně určuje exon
nukleotidové změny a uvádí frameshift se stop kodonem v následujícím exonu.
Runtime se řídí podrobným postupem a příkladem z Appendix D. Původní Readme je
ve zdrojovém snapshotu zachován beze změny pro audit.

V koncové hraniční větvi se podle metodického upřesnění ENIGMA VCEP z
15. října 2026 posuzují dvě polohy současně: první změněná aminokyselina i nově
zavedený terminační kodon musí ležet na kritické hranici nebo před ní. Jen tehdy
se z jednoho řádku Table 4 použijí společně PVS1 a PM5 PTC. Pokud je první
změněná aminokyselina za hranicí nebo je terminační kodon za hranicí, nepoužije
se ani jeden kód. Pokud změna začíná před hranicí a polohu terminačního kodonu
nelze určit, ARIANE klasifikaci nepublikuje a vyžádá odbornou revizi. Například `BRCA1
c.5556_5560del p.(Tyr1853AspfsTer25)` začíná před hranicí p.1854, ale končí až
na p.1877, a proto nezíská PVS1 ani PM5 PTC. Krátký frameshift se stejným
začátkem a stop kodonem na p.1854 splní obě podmínky.

#### 3.2.1 PM5 PTC v posledním exonu

PVS1 a PM5 PTC zůstávají v posledním exonu párovou větví jednoho řádku Table 4.
ARIANE nezávisle nepřepíná jejich síly a při neúplném proteinovém následku
postupuje fail-closed. Rozhodnutí i obě kontrolované polohy jsou součástí
uživatelského důvodu a decision trace.

#### 3.2.2 PVS1 z RNA evidence

Primárním automatickým zdrojem je přesné alelové rozhodnutí v ENIGMA
Specifications Table 4. Kód označený `(RNA)` již představuje konečný výsledek
VCEP pro pozorovaný molekulární dopad na úrovni transkriptu. ARIANE proto z
Table 4 přímo převezme `PVS1`, `PVS1_Strong`, `PVS1_Moderate`,
`PVS1_Supporting` nebo `PVS1_N/A`, aniž by znovu odhadovala váhu jednotlivých
RNA produktů. Shoda musí být přesná v genu a c. HGVS a zdrojová verze i checksum
se zapisují do auditu. Aktuální Table 4 obsahuje 144 takových alelových pravidel:
142 přiděluje PVS1 RNA a dvě určují N/A.

Searchable Table 4 workbook vynechává alelu A u `BRCA2 c.8487+2T>`, zatímco
Appendix D, Figure 6 continued, strana 21, uvádí `c.8487+2T>A/C/G` jako PVS1.
Generátor zachovává původní workbook beze změny v `source_rows` a přidává pro
`c.8487+2T>A` samostatně evidovanou runtime opravu `PVS1` Very Strong. Snapshot
ukládá identitu opravy, lokaci v Appendixu a SHA-256 zdrojového souboru. Pokud
budoucí Table 4 workbook alelu doplní, generátor se zastaví, aby se oprava
neaplikovala dvakrát.

Supplementary Table 2 se používá jako úplný oficiální zdroj známé RNA evidence.
Její standardizovaná kategorie je výsledkem kurátorského kódování ENIGMA. Pro
pacientskou mRNA bez alelově specifické kvantifikace Appendix E vyžaduje
konsenzuální posouzení, zda jde o apparent near-complete, incomplete nebo no
impact. ARIANE považuje toto posouzení za již provedené pouze u přesných ST2
řádků, které ENIGMA zařadila do kategorie `Patient not allele-specific;
aberrant transcripts consistent with loss of function`.

Navazující odborné upřesnění z 19. listopadu 2026 opravilo původní interpretaci
allele-specific kategorií. Pouze `Patient plus allele-specific to confirm not
leaky; aberrant transcripts consistent with loss of function` výslovně
potvrzuje, že leaky splicing byl vyloučen, a může u jednoznačného RNA následku
použít plnou Table 4 sílu. Kategorie `Patient plus allele-specific; aberrant
transcripts consistent with loss of function` sama leaky splicing nevylučuje a
zůstává vždy k odborné revizi bez automatických bodů.

Automatické `PVS1_RNA` z ST2 vyžaduje současně:

- přesnou shodu genu a c. HGVS v checksumovaném ST2 snapshotu;
- kategorii pacientské mRNA bez alelově specifické kvantifikace nebo
  allele-specific kategorii s explicitním potvrzením `to confirm not leaky`;
- alespoň jeden propojený zdrojový řádek ST3;
- jednoznačný výsledek delece celého exonu;
- jednoznačné mapování tohoto exonu na použitelnou výchozí sílu PVS1 v Table 4.

Síla se určuje obecnou maticí Appendix E pro apparent near-complete výsledek bez
alelově specifické kvantifikace. Výchozí PVS1 se změní na PVS1 Strong RNA,
PVS1 Strong na PVS1 Moderate RNA, PVS1 Moderate zůstává Moderate RNA a
PVS1 Supporting zůstává Supporting RNA. Allele-specific kategorie s explicitním
potvrzením `to confirm not leaky` používá výchozí Table 4 sílu beze snížení.
Kategorie bez tohoto potvrzení, komplexní, částečné nebo nejednoznačné
transkriptové výsledky se automaticky nebodují. ARIANE je předvyplní k odborné
revizi a výslednou sílu neodhaduje.

Pokud backend doporučí manuální kritérium, rozhraní otevře sekci odborné
evidence a zobrazí návrh s přímým odkazem na předvyplněný formulář. U RNA
evidence je stejné tlačítko také přímo v RNA upozornění. Návrh kritérium sám
nezaškrtne. Síla, body a amended výsledek vzniknou až po aktivním výběru
uživatelem, doplnění povinných údajů a úspěšné backendové kontrole.

Kritérium lze přijmout až po úplné manuální revizi podle Appendix E. Backend
vyžaduje mRNA-only assay, transkript, tkáň nebo buněčný typ, posouzení NMD,
závěr o poškozujícím RNA efektu, údaj o zbývajícím funkčním transkriptu a
kurátorem určenou podporovanou sílu.

Při přijetí `PVS1_RNA` se podle Figure 1B odstraní slabší predikční evidence pro
stejný splice mechanismus, například PP3, BP4, BP7, BP1 nebo predikční PS1.
Proteinová funkční evidence PS3/BS3 se automaticky nemaže, protože může
popisovat jiný mechanismus; případná kombinace se označí k odborné kontrole.

Pracovní odborná interpretace z 9. září 2026 rozlišuje samotný průkaz
aberrantního sestřihu od dalšího funkčního výsledku. Assay, který pouze ukazuje
aberrantní RNA, podporuje PVS1 RNA a nesmí současně vytvořit PS3. PS3 lze
zachovat, pokud ENIGMA Specifications Table 9 výslovně doporučuje PS3 po
zohlednění sestřihu nebo pokud úplná odborná revize doloží proteinový či buněčný
funkční dopad nad rámec pouhé detekce aberrantního transkriptu.

U `BRCA1 c.5074G>A/C` Table 9 uvádí PS3 Strong podle funkčního výsledku Findlay
et al. a ST2 obsahuje samostatnou RNA evidenci. U `BRCA2 c.7976G>A/C` Table 9
uvádí PS3 Strong podle funkčního výsledku Biswas et al. a ST2 opět popisuje RNA
evidenci. `BRCA1 c.5074G>A/C` zůstávají kvůli komplexnímu RNA výsledku k ručnímu
zvážení. `BRCA2 c.7976G>A/C` mají jednoznačnou deleci exonu 17, ale jejich
allele-specific kategorie explicitně nevylučuje leaky splicing. ARIANE je proto
ponechá k odborné revizi bez automatické síly PVS1 RNA. ENIGMA VCEP v
metodickém upřesnění z 15. října 2026 potvrdil, že PVS1
RNA a PS3 nebo BS3 lze zachovat současně, pokud představují odlišné evidenční
příspěvky. Assay prokazující pouze aberantní sestřih podporuje PVS1 RNA, nikoli
současně PS3. ARIANE proto při kombinaci stále vyžaduje kontrolu rozsahu assay,
provenance a nezávislosti a upozorňuje na zákaz dvojího započtení stejného
experimentálního pozorování.

Stejný PMID v poli funkčního assay a v přehledu publikovaných splice výsledků
není automaticky druhé kritérium ani důkaz dvojího započtení. Jedna publikace
může obsahovat více experimentů a Table 9 může popisovat kombinovaný mRNA a
proteinový assay. Jde však o povinný signál ke kontrole provenance. ARIANE proto
takový překryv rozpozná a uvede konkrétní PMID v RNA review. Automaticky započítá
Table 9 funkční výsledek pouze jednou. Před současným použitím PVS1 RNA musí
kurátor doložit nezávislou RNA evidenci nebo popsat, které odlišné assay a
pozorování v téže publikaci podporují jednotlivá kritéria. U `BRCA2 c.7976G>A`
je překryvový PMID `33293522`; automaticky použitý PVS1 RNA záznam používá
samostatné ST3 zdroje PMID `28339459`, `18451181` a `12624152`.

Pokud Table 9 uvádí konkrétní publikovaný splice výsledek s PMID odlišnými od
PMID funkčního assay pro PS3 nebo BS3, ARIANE tento popis a odkazy předvyplní do
manuálního formuláře PVS1 RNA. Jde pouze o kurátorský kontext. Table 9 tím
nevytváří automatické PVS1 RNA, neurčuje jeho sílu, formulář sama nezapne a
nepřidá žádné body. Kurátor musí nadále ověřit assay, relevantní transkript,
kvantifikaci, NMD, zbývající funkční transkript a větev Appendix E. PMID použitý
současně pro funkční assay se jako nezávislý RNA zdroj nepředvyplní.

Supplementary Table 16 propojuje přesné alely z RNA větví Table 4 s původními
zdroji. U přesné shody genu a c. HGVS ARIANE vloží dostupné PMID do manuálního
RNA formuláře. Tabulka sama neobsahuje Appendix E váhu a sama kód ani sílu
neurčuje; konečné alelové rozhodnutí se přebírá z Table 4. Řádky označené pouze jako
personal communication nebo internal lab contributor zůstávají v lossless
snapshotu, ale bez publikovaného PMID se do citačního předvyplnění nepřenášejí.

Například `BRCA1 c.4185G>A` má v Supplementary Table 2 nekvantifikovanou
pacientskou mRNA s delecí exonu 12, standardizovanou LoF kategorii a čtyři
propojené studie v ST3. Delece exonu 12 se jednoznačně mapuje na výchozí PVS1 v
Table 4. Appendix E proto dává `PVS1 Strong (RNA)`. Predikční PP3 se při použití
přímé RNA evidence nezapočítá.

Další automatickou cestou jsou novější publikované ENIGMA BRCA1/2 VCEP
assertions pro přesnou variantu v referenčním transkriptu se specifikací v1.2 a
s výslovně určenou konečnou RNA silou. Tyto záznamy se
nečtou za běhu přímo z ERepo API. Po kontrole se zařazují do verzovaného souboru
`backend/data/enigma_erepo_pvs1_rna_registry.json`, jehož checksum kontroluje
backend při startu. Síla ani body se z textu za běhu neodhadují.

Datové vydání `2026-11-09` obsahuje šest přesných aktuálních assertions. Oproti
předchozí verzi přidává `BRCA2 c.7976+5G>T` a `BRCA2 c.8486A>G`; u obou ENIGMA
BRCA1/2 VCEP v aktuální metodě v1.2 výslovně uzavřel `PVS1 (RNA) Very Strong`.
CI navíc porovnává hlavní ERepo snapshot s tímto schváleným registrem. Nová
aktuální v1.2 assertion s explicitní konečnou RNA vahou proto nemůže při
aktualizaci zdrojů zůstat bez povšimnutí. Kontrola pouze zastaví datové vydání;
runtime nadále neodvozuje sílu automaticky z volného textu.

První vydání registru je označené jako `partial_verified_seed`. Neobsahuje tedy
všechny existující ERepo záznamy. Pokud v něm varianta není, znamená to pouze,
že ARIANE nemá schválený lokální záznam pro automatické použití. Nejde o tvrzení,
že RNA evidence nebo ERepo assertion neexistuje. V takovém případě zůstává
standardní předvyplněná odborná revize bez bodů.

Aktualizace registru se provádí jako datové vydání:

1. Z živého ERepo se vyberou nové nebo změněné ENIGMA BRCA1/2 záznamy s PVS1.
2. U každého kandidáta se ověří přesná HGVS, referenční transkript, CSpec ID,
   verze 1.2.0, RNA mechanismus, konečná síla, datum publikace a assertion UUID.
3. Záznam se přidá až po odborné kontrole. Celková klasifikace P/LP sama
   nestačí a síla se nedopočítává z volného textu.
4. Zvýší se verze registru, počet záznamů a SHA-256 v metadata souboru.
5. Regresní test ověří přidělený kód, sílu, body, auditní stopu a potlačení
   překrývající se Figure 1A evidence.

Pokud se přesné PVS1 RNA rozhodnutí použije z ERepo registru, Table 4 nebo z
uvedené jednoznačné ST2 větve, Figure 1A se pro tuto klasifikaci nevyhodnocuje a
SpliceAI se nevyžaduje. Stejně se postupuje u přesného `PVS1_N/A (RNA)` z Table 4:
body se nepřidají, ale predikční větev nemůže přepsat pozorovaný RNA závěr.
Audit uvádí stav `not_applicable` a
`replaced_by_curated_pvs1_rna=true`. Výpadek SpliceAI proto nemůže zablokovat
výsledek, který už stojí na přímé schválené RNA evidenci.

Při souběhu zdrojů se používá jedno explicitní pořadí: schválená aktuální ERepo
assertion, přesné alelové rozhodnutí Table 4 a potom jednoznačná větev ST2.
Výběr zdroje je společný pro pravidlo PVS1 RNA, rozhodnutí o potřebě SpliceAI i
kontrolu úplnosti výsledku. Audit vždy uvádí vybraný zdroj a jeho vlastní verzi
a checksum.

Stejný postup se používá pro přesné záznamy ST2 označené jako `last base`.
Poslední nukleotid exonu se neposuzuje jako kanonická donorová nebo akceptorová
pozice `+/-1,2`. Automatické body vzniknou jen při splnění všech výše uvedených
podmínek. Ostatní záznamy zůstávají v předvyplněné odborné revizi.

### 3.3 PS3 a BS3

Zdroj: ENIGMA Specifications Table 9 v1.2.

Vyhledávání používá přesný klíč `gene:c_notation`. Automaticky se použijí pouze řádky s přiřazeným PS3 nebo BS3 a podporovanou silou.

Table 9 obsahuje také řádky, ve kterých PS3 ani BS3 nebylo splněno. Tyto řádky zůstávají součástí lossless snapshotu, ale nevytvářejí kritérium.

Specifications Table 9 obsahuje pouze doporučení `PS3 Strong`, `BS3 Strong`
nebo žádný použitelný kód. ARIANE z ní neodvozuje jiné síly. U každého nalezeného
řádku zachovává a v API i v rozhraní zpřístupňuje celý standardizovaný text,
publikovaný RNA výsledek, Table 9 SpliceAI, příznak predikovaného nebo
pozorovaného sestřihu a všechny uvedené výsledky assayů. Důvod kritéria se
nezkracuje.

Figure 1C určuje, jaký typ assay je pro danou větev použitelný. U intronických,
synonymních a exonic variant s predikovaným nebo pozorovaným splice efektem je
způsobilý pouze assay hodnotící mRNA i protein. U exonic variant bez splice
efektu je způsobilý proteinový assay nebo kombinovaný assay mRNA a proteinu.
Rozhodovací graf zobrazuje tento požadovaný rozsah. Netvrdí, že konkrétní
publikace použila určitý mechanismus, pokud to zdrojový řádek výslovně
nedokládá.

`Specifications Table 9` není totéž jako `Appendix E Table 9`. První je
variantový seznam doporučení PS3 a BS3. Druhá popisuje vážení RNA evidence pro
PVS1 RNA. ARIANE je vede jako dva oddělené zdroje a nepřenáší sílu mezi nimi.

Sloupec `Splicing Prediction` v Table 9 zaznamenává nejvyšší ze čtyř delta
skóre SpliceAI s oknem 10 kb, které ENIGMA použila jako kontext při posouzení
funkčních testů pro PS3 a BS3. Tato hodnota nepřepisuje SpliceAI výsledek
konfigurovaného zdroje pro Figure 1A, tedy pro PP3, BP4, BP7 a BP1, ani pro
splice podmínku proteinového PS1 u hodnocené varianty.

Pokud se obě hodnoty liší, ARIANE zobrazí obě hodnoty a jejich původ. Jestliže
leží v různých ENIGMA pásmech `<= 0,1`, `> 0,1 a < 0,2` nebo `>= 0,2`, výstup
vyžaduje odbornou kontrolu provenance SpliceAI. Table 9 se přesto nadále použije
pro své explicitní doporučení PS3 nebo BS3 a pro publikovanou RNA informaci.
Pokud konfigurovaný SpliceAI výsledek chybí, hodnota z Table 9 jej nenahrazuje a
závislá automatická kritéria zůstávají nedostupná.

Funkční evidence se do automatické klasifikace nepřidává z tutorialu ani z
variantově specifického lokálního záznamu. Varianta získá PS3 nebo BS3 pouze
tehdy, když přesný řádek úplné ENIGMA Table 9 obsahuje aplikovatelné doporučení.
Jinak se kritérium nepřidělí a případná další publikovaná evidence patří do
odborné revize podle Figure 1C a Appendix E.

PS3 a BS3 nemají dva oddělené lookup moduly. Obě kritéria jsou opačné výsledky
stejného kalibrovaného funkčního hodnocení a proto je společně vrací
`backend/reference_data/table9.py`; v klasifikačním DAG je zpracovává uzel
`rule.functional.table9`. Samostatná BP7 RNA větev tento výsledek pouze čte,
nevytváří náhradní BS3.

### 3.4 PP4 a BP5

Pravidla a variantová data mají oddělené verze. ENIGMA VCEP v1.2 určuje
způsob aplikace PP4/BP5 a přesné LR prahy:

| Kritérium | Supporting | Moderate | Strong | Very Strong |
| --- | ---: | ---: | ---: | ---: |
| PP4 | LR >= 2,08 | LR >= 4,3 | LR >= 18,7 | LR >= 350 |
| BP5 | LR <= 0,48 | LR <= 0,23 | LR <= 0,05 | LR <= 0,00285 |

Variantově specifická data pocházejí z UCSC ENIGMA tracku `BRCA1/BRCA2
likelihood for PP4 and BP5`, vydaného 18. srpna 2026. Track je průběžně
aktualizován odděleně od verze specifikace. Aktuální release obsahuje
publikovaně kombinované klinické LR z Easton 2007, Parsons 2019, Li 2020,
Caputo 2021 a Zanti 2025. Podle záznamu sestavení UCSC byla aktualizace
provedena na žádost spolupracovníků ENIGMA. Parsons iCOGS case-control
příspěvek byl nahrazen Zanti ccLR kvůli překryvu kohort. Zdroj současně uvádí,
že u reziduálních Parsons a Easton dat nelze vyloučit částečný překryv.

ARIANE používá zdrojové `combinedLR` jako jeden vydavatelem kombinovaný celek.
Jednotlivé publikační komponenty zachovává pro audit, ale znovu je nenásobí.
Sílu kritéria vždy odvodí z `combinedLR` pomocí přesných prahů v1.2. Nepřebírá
zaokrouhlený ACMG štítek z tracku a nepřevádí posterior probability ani IARC
třídu na PP4/BP5.

Připnuté vstupy a odvozený snapshot jsou:

- `data/sources/enigma/BRCAmfa.hg38.2026-11-05.bb`,
- `data/sources/enigma/BRCAmfa.hg38.2026-11-05.bed`,
- `data/sources/enigma/clinical_lr_sources.manifest.json`,
- `data/precomputed/brca_pp4_clinical_lr_snapshot.index.json`,
- `data/precomputed/brca_pp4_clinical_lr_snapshot.metadata.json`.

BigBed i textový BED mají samostatný SHA-256 checksum. Manifest rozlišuje
`target_specification` a `clinical_lr_data_release`, popisuje přesných 26 polí
`bed9+17`, očekává 13 182 zdrojových řádků a zakazuje runtime síťový lookup i
automatickou aktivaci nové verze.

Odvozený JSON snapshot i jeho metadata se zapisují jako UTF-8 s konci řádků
LF bez ohledu na operační systém, na kterém probíhá sestavení. Checksum je proto
shodný po Git checkoutu na Windows i Linuxu.

Každá zdrojová `c.` notace před uložením projde stejným lokálním
`biocommons.hgvs` enginem jako uživatelský vstup. Builder vyřadil 235 řádků,
které neprošly lokálním ověřením reference; žádný není vynechán kvůli absenci
transkriptové notace. Snapshot obsahuje 12 947 normalizovaných variant.
Z nich má 5 863 použitelnou číselnou hodnotu combined LR a 7 084 má pouze
vyloučené case-control pozorování. UCSC ve vydání z 5. listopadu 2026 sloučilo
ekvivalentní alely. V aktuálním snapshotu proto nejsou konfliktní duplicitní
řádky; obecná kontrola konfliktů při importu zůstává zachována.

Podle pokynu ENIGMA VCEP, zveřejněného v UCSC Methods a Changelogu,
se Zanti 2025 ccLR s označením `No evidence*` do combined LR nezapočítává.
Důvodem jsou nedostatečné počty nosičů nebo u BRCA2 data pouze z jednoho
datasetu. Zdrojovou hodnotu ARIANE uchovává s
`included_in_combined_lr=false` a důvodem vyloučení. Nezvyšuje počet použitých
typů evidence ani příspěvků pro samostatné BP5 Strong. Připnutý snapshot
obsahuje 8 261 takových vyřazených ccLR; 1 177 záznamů má vedle nich jinou
klinickou evidenci. Hodnotu combined LR stále přebírá ARIANE od vydavatele.
Při importu kontroluje, že kombinace u označeného ccLR odpovídá součinu
ostatních zveřejněných typů v mezích zaokrouhlení.

`likelihood_ratio_status` rozlišuje `available` pro kladné LR,
`source_reported_zero` pro nulu uvedenou vydavatelem,
`no_informative_evidence` pro záznam bez použitelné klinické složky a
`unavailable_conflict` pro nevyřešený konflikt řádků. Prázdná hodnota se
nikdy nepřevádí na nulu. Snapshot obsahuje 5 835 kladných LR, 28 nul a
7 084 záznamů bez informativního LR. U poslední skupiny se nepřiděluje
PP4 ani BP5 a nevzniká automatický požadavek na potvrzení tohoto ccLR.

Například `BRCA1 c.509G>A` používá LR `0,039469`, tedy BP5 Strong;
`BRCA1 c.4185G>A` používá LR `328,18`, tedy PP4 Strong.
`BRCA2 c.9891_9894dup` má LR `0,41018`, tedy BP5 Supporting.
Po sloučení zdrojových alel má `BRCA1 c.5266dup` jediné publikované
combined LR `1,3618e90`, tedy PP4 Very Strong. Síla ani počet bodů se
neodvozují z počtu dřívějších duplicitních řádků.

Síla BP5 a její použití v konečné klasifikační kombinaci jsou dvě oddělená
rozhodnutí. ENIGMA Table 3 dovoluje Class 2 z jediného Strong benigního kódu
jen při více typech evidence. ARIANE proto u BP5 Strong zachovává agregované
typy klinické evidence. Samotné BP5 Strong vede k Class 2 pouze tehdy, když
zdroj dokládá více typů evidence.

Veřejný výsledek obsahuje audit `clinical_lr_audit`. Zobrazuje použité nebo
nepoužité LR, data release, publikační komponenty, klinické typy evidence,
stav LR, zdrojem hlášené omezení překryvu a důvod případné manuální revize.

Pro každý záznam se obecně porovnává také zdrojový štítek `ACMGcode` s
výsledkem získaným aplikací prahů aktivní VCEP politiky na numerické
`combinedLR`. Porovnání nepoužívá seznam variant ani výjimky. Pokud se výsledky
liší, veřejný výstup ukáže zdrojový štítek, výsledek podle VCEP, použitou
číselnou hranici a informaci, že klasifikace používá výsledek VCEP. Zdrojový
štítek zůstává auditním údajem a nemění body. Neznámý formát zdrojového štítku
je porušením datového kontraktu a načtení snapshotu zastaví.

Ruční PP4/BP5 rozlišuje tři stavy zdroje:

- `ENIGMA recognised source`: uživatel vybere publikaci nebo dataset uvedený
  v ENIGMA podkladech nebo v aktuálním ENIGMA tracku.
- `Other reviewed source`: vyžaduje citaci, jméno reviewera a metodické
  zdůvodnění kompatibility s ENIGMA PP4/BP5.
- `Unreviewed source`: hodnota se zachová v auditu, ale kritérium se nepoužije.

Toto označení záměrně nepoužívá název `Appendix B` pro Caputo 2021 a Zanti
2025. Tyto novější zdroje jsou součástí aktuálního ENIGMA tracku, ale nejsou
součástí původního seznamu publikací v Appendix B v1.2. Sekundární databáze,
například CANVarUK, může pomoci hodnotu najít, ale nenahrazuje primární zdroj.
Při kombinaci PP1, BS4 nebo PS4 s PP4/BP5 backend vyžaduje potvrzení nezávislosti
pozorování a textové zdůvodnění.

Aktualizace zdroje se kontroluje příkazem:

```powershell
.\venv\Scripts\python.exe scripts\check_enigma_clinical_lr_update.py
```

Návratový kód `0` znamená, že vzdálený BigBed odpovídá připnutému checksumu.
Kód `2` znamená dostupnou změnu. Volba `--candidate-dir <adresar>` uloží nový
soubor a auditní JSON pouze jako neaktivní kandidát. Detekce nikdy sama
nezmění manifest ani produkční snapshot.

Kontrola se provádí nejméně jednou měsíčně a před každým releasem ARIANE.
Aktivace nové datové verze vyžaduje kontrolu changelogu a schématu, převod
BigBed na BED, nový checksum, rebuild snapshotu, diff počtů a variant, kontrolu
přechodů přes LR prahy, cílené regresní testy, kompletní test suite a zapsané
odborné schválení. Teprve potom se v jednom commitu aktualizuje manifest,
zdrojový soubor, snapshot, testy a dokumentace.

Normativním zdrojem pravidel je [ENIGMA BRCA1/2 VCEP v1.2](https://cspec.genome.network/cspec/ui/svi/doc/GN092?version=1.2.0).
Provenance aktuálních dat je uvedena na [UCSC ENIGMA track page](https://hgdownload.soe.ucsc.edu/hubs/enigma/enigma.html)
a v [záznamu sestavení UCSC](https://github.com/ucscGenomeBrowser/kent/blob/master/src/hg/makeDb/doc/enigma.txt).

### 3.5 PS1 na proteinové úrovni

Proteinové PS1 používá oficiální ENIGMA Supplementary Table 7 jako referenční
P/LP klasifikační dataset. Z jeho 146 P/LP variant je 60 normalizovaných
missense referencí zařazeno do proteinového PS1 registru. Každý záznam má
samostatný stav `eligible`, `excluded` nebo `review_required`. P/LP třída ve
ST7 je přijatým klasifikačním základem reference, ale nenahrazuje
PS1-specifickou kontrolu identity, mechanismu a splice efektu.

PS1 vyžaduje:

- missense variantu,
- stejnou normalizovanou missense substituci jako známá P/LP varianta,
- jinou nukleotidovou změnu,
- P/LP klasifikaci v ENIGMA ST7 v1.2, samostatně ověřenou aktuální
  ENIGMA/ClinGen VCEP assertion nebo úplnou lokální reklasifikaci podle uvedené
  verze ENIGMA VCEP,
- SpliceAI nejvýše 0,1 u reference i hodnocené varianty,
- žádný potvrzený škodlivý splice efekt u obou variant po kontrole definovaných
  verzovaných ENIGMA zdrojů.

Patogenní referenční varianta dává PS1 Strong. Likely Pathogenic referenční varianta dává PS1 Moderate.

Proteinové PS1 používá pro hodnocenou variantu SpliceAI výsledek z
konfigurovaného ENIGMA-kompatibilního zdroje. Hodnota `spliceai_prediction` z
Table 9 je auditní kontext funkčního přezkumu PS3/BS3 a tento výsledek
nenahrazuje. Pokud je konfigurovaný výsledek nedostupný, proteinové PS1 se
automaticky nepřidělí. Rozdíl proti Table 9 se zobrazí a rozdíl mezi ENIGMA
predikčními pásmy vyžaduje odbornou kontrolu provenance.

Automatické body lze přidat pouze ze záznamu se stavem `eligible` v
`backend/data/ps1_protein_reference_registry.json`. Registr nyní obsahuje 85
missense referencí z aktuálního ERepo v1.2 a ST7: 63 `eligible` a 22
`excluded`. Každý záznam obsahuje
původ klasifikace, splice stav reference, SpliceAI provenance, kontrolované
zdroje, datum, checksum podkladu a známé PS1 závislosti. Validátor odmítá přímou
i delší známou kruhovou závislost. U ST7 je závislost nastavena na `false`,
protože IARC klasifikace pochází z historického multifaktoriálního likelihood
referenčního souboru, nikoliv z aplikace proteinového PS1. Neznámý stav u nové
assertion nepřidělí body a zůstává pouze podkladem pro odbornou revizi.

Záznam `review_required` se zobrazí jako předvyplněný kandidát pro
strukturovanou manuální revizi `PS1_PROTEIN`, bez bodů. Záznam `excluded` se
zobrazí s důvodem vyloučení a nelze jej manuálně potvrdit jako proteinové PS1.
Potvrzený nebo predikovaný splice efekt proteinové PS1 vylučuje. Konfliktní
nebo neúplná evidence vede k revizi.

ARIANE u kandidáta předvyplní c. a p. notaci reference, přijatou klasifikaci a
zdroj, shodu proteinového následku, odlišnost nukleotidové změny, dostupné
SpliceAI výsledky a kontrolu definovaných RNA/splice zdrojů. Aktuální ENIGMA
VCEP assertion se čte z povinného lokálního ERepo snapshotu. Živý ClinVar a
ERepo se používají pouze k porovnání. Nedoložené podmínky zůstávají viditelně
neuzavřené.

ERepo snapshot vzniká z úplného exportu a detailu každé vybrané assertion.
Ukládá UUID, přesný assertion method ID, verzi pravidel, klasifikaci, evidence
codes, datum schválení a odkaz na zdroj. Starší verze a záznamy bez explicitní
verze zůstávají pouze auditním kontextem.

Stav `none_identified` neznamená, že splice efekt neexistuje. Znamená pouze, že
nebyl nalezen při kontrole přesně uvedených verzí ENIGMA Table 9 a
Supplementary Table 2.

PS1 pro stejný splice efekt se automaticky neboduje. Aplikace pouze označí kandidáta pro strukturovanou manuální revizi.

Manuální formulář pro proteinové PS1 přijímá referenční c. HGVS. Backend
referenci normalizuje proti nakonfigurovanému transkriptu, odvodí a ověří její
p. následek, porovná jej s hodnocenou variantou a získá SpliceAI pro obě
varianty ze stejného profilu. Současně ověří přesnou referenci v ClinVar a
ClinGen ERepo. Frontend pouze zobrazí vrácená fakta.

Hvězdičky ClinVar popisují review status a žádný jejich počet nekvalifikuje
referenci pro PS1. Samostatně identifikovaná assertion příslušného ENIGMA/ClinGen
VCEP může být způsobilá nezávisle na aggregate star rating. Běžný ClinVar
aggregate závěr nepředvyplňuje klasifikaci reference, její ověření, klasifikační
zdroj ani evidenční reference. Jinak by se závěr klasifikace znovu použil jako
její vlastní podklad. Ani u skutečné VCEP assertion se nepřeskakuje kontrola
definovaných RNA/splice zdrojů a přímé reciproční PS1 závislosti. Nedostupné p.
odvození nebo SpliceAI zůstane nedostupné a PS1 se nepřidá.

### 3.6 PP3

PP3 Supporting má dvě automatické větve.

SpliceAI větev:

- SpliceAI alespoň 0,2,
- pouze pro povolené typy, například synonymous, missense, in-frame a intronic,
- nepoužívá se jako obecné PVS1 pro nonsense, frameshift, exonové CNV nebo canonical splice-site varianty.

Runtime používá profil `enigma-brca-v1.2-appendix-j-spliceai-raw-10kb-v3`:
GRCh38, `distance=10000`, `mask=0`, `basic` anotaci a referenční transkript
daného genu. Skóre je maximum `DS_AG`, `DS_AL`, `DS_DG` a `DS_DL` pouze v
jednom přesně odpovídajícím řádku referenčního transkriptu. Není to maximum přes
všechny transkripty. Pro BRCA1 musí řádek současně obsahovat
`ENST00000357654.9` a `NM_007294.4`, pro BRCA2 `ENST00000380152.8` a
`NM_000059.4`. Jiná verze accessionu se nepovažuje za shodu. Stejné podmínky
platí pro živou odpověď i runtime cache.

Lokální služba používá z GENCODE v49 basic pouze checksumované řádky těchto
závazných referenčních transkriptů. Plná GENCODE anotace dávala stejné
referenční skóre, ale před jeho výběrem zbytečně počítala všechny překrývající
se transkripty. U některých pozic to znamenalo desítky modelových predikcí a
timeout. Instalační kontrola vyžaduje přesný checksum omezené anotace a pro
každou validační variantu přijme právě jeden výsledkový řádek.

Kontrolní dotaz pro `BRCA2 c.7805+9T>G` dne 10. září 2026 vrátil v referenčním
řádku `DS_AG=0,030`, `DS_AL=0,016`, `DS_DG=0,206` a `DS_DL=0,049`. Hodnota
použitá ARIANE je proto `0,206`, v UI zaokrouhleně `0,21`. Vyšší hodnota z
jiného transkriptu by tuto hodnotu nepřepsala.

Povolené typy jsou uzavřený seznam. Obecné `deletion`, `insertion`, `duplication`
nebo `delins` bez potvrzeného in-frame proteinového následku do Figure 1A
nevstupují. U intronické varianty musí být z `c.` notace ověřitelné, že nejde o
donorovou nebo akceptorovou pozici `+/-1,2`. Neznámý proteinový následek ani
chybějící intronická pozice se nepovažují za splněnou podmínku.

Operace v `c.` notaci sama neurčuje proteinovou větev. DNA `delins`, který podle
lokálního referenčního transkriptu způsobí jednu aminokyselinovou substituci, se
pro rozhodování klasifikuje jako `missense`. Proteinová delece, inserce,
duplikace nebo skutečný proteinový `delins` vstoupí do odpovídající in-frame
větve. Proteinový `delins`, jehož ověřený následek obsahuje předčasný `Ter`, má
samostatný interní typ `ptc_delins` a vstoupí do stejné Table 4 větve PVS1 a
PM5 PTC jako nonsense a frameshift. První terminační kodon vložené proteinové
sekvence určuje polohu PTC; varianta se neposuzuje jako běžný in-frame delins ve
Figure 1A. Frameshift, synonymous a jednoduchý nonsense následek zůstávají ve
svých vlastních větvích. Zdrojové pole typu varianty z BRCA Exchange snapshotu
je auditní údaj a runtime typování nepřebíjí.
Pokud u coding DNA `delins` nelze proteinový následek určit, ARIANE nevrátí
klasifikaci. Odpověď vysvětlí, že bez následku nelze vybrat PTC nebo Figure 1A
větev.

BayesDel_noAF větev:

- missense nebo in-frame varianta v klinicky významné funkční doméně,
- BRCA1: BayesDel_noAF alespoň 0,28,
- BRCA2: BayesDel_noAF alespoň 0,30.

BayesDel se vyhodnocuje pouze po skutečném výsledku SpliceAI a průchodu
příslušnou větví Figure 1A. Chybějící SpliceAI není pásmo `no impact` ani
`not informative`. Při nedostupném SpliceAI se výsledek Figure 1A označí jako
nedostupný a automatická klasifikace se nevrátí. Timeout nebo dočasná síťová
chyba se vrací jako `spliceai_temporarily_unavailable` s `retryable: true` a
konkrétním důvodem zdroje. Skutečně naměřené SpliceAI větší než 0,1 a menší než
0,2 zůstává oficiálním pásmem `not informative`.
U missense nebo in-frame varianty může tato větev podle Figure 1A pokračovat
přes funkční doménu k BayesDel.

PP3 se nepřičítá současně s aplikovaným PVS1.

### 3.7 BP4

BP4 Supporting vyžaduje potvrzený nízký SpliceAI. Chybějící skóre se nepovažuje za nulové.

Pro missense a in-frame variantu uvnitř funkční domény platí:

- SpliceAI nejvýše 0,1,
- BRCA1 BayesDel_noAF nejvýše 0,15,
- BRCA2 BayesDel_noAF nejvýše 0,18.

Pro synonymous variantu uvnitř domény a pro podporovanou intronickou variantu se používá potvrzené SpliceAI nejvýše 0,1 podle příslušné větve pravidla.

### 3.8 BP7

BP7 Supporting se používá společně s BP4.

U synonymous variant uvnitř funkční domény vyžaduje aplikované BP4 a SpliceAI nejvýše 0,1. U intronických variant se navíc kontroluje, že pozice neleží v konzervovaném donorovém nebo akceptorovém motivu.

Hraniční intronické pozice jsou testovány doslovně. BP7 Supporting začíná na
donorové pozici `+7` a akceptorové pozici `-21`. Pozice `+6` a `-20` mohou při
nízkém SpliceAI splnit BP4, ale nikoli BP7.

Synonymous varianta mimo funkční doménu je řešena přes BP1, nikoli přidáním BP7.

RNA větev BP7 Strong vyžaduje manuální strukturovanou revizi.

### 3.9 BP1

BP1 Strong se používá pro missense, synonymous a in-frame varianty mimo klinicky významnou funkční doménu, pokud je SpliceAI potvrzeně nejvýše 0,1.

U víceaminokyselinových in-frame variant se poloha neurčuje pouze z prvního
rezidua. Parser zachová celý explicitní proteinový interval a doménová větev
Figure 1A kontroluje jeho překryv se všemi funkčními doménami. Pokud kterákoli
část intervalu doménu překrývá, varianta se nepovažuje za variantu mimo doménu
a BP1 Strong se nepřidělí. Stejný intervalový výpočet používají také větve
PP3/BP4 a kontrola BP7 Strong (RNA).

Použité domény:

| Gen | Doména | Aminokyselinový rozsah |
| --- | --- | --- |
| BRCA1 | RING | 2 až 101 |
| BRCA1 | coiled-coil | 1391 až 1424 |
| BRCA1 | BRCT | 1650 až 1857 |
| BRCA2 | PALB2 binding | 10 až 40 |
| BRCA2 | DBD | 2481 až 3186 |

Chybějící SpliceAI znamená, že BP1 nelze použít.

Příklad: `BRCA1 c.3247A>G p.(Met1083Val)` leží mimo uvedené domény. Broad
SpliceAI s profilem Appendix J pro referenční transkript `ENST00000357654.9`,
který odpovídá `NM_007294.4`, vrací maximum raw delta `0,01`. Varianta proto
splňuje BP1 Strong.

## 4. Kritéria vyžadující manuální revizi

Automatická Module 1 klasifikace nepřidává PS4, PM3, PP1, BS2 ani BS4. PVS1 RNA
přidává jen z přesného konečného rozhodnutí VCEP v Table 4, z ověřeného lokálního
ERepo registru nebo z jednoznačné ST2/Appendix E větve popsané v části 3.2.2.
PP4 a BP5 přidává pouze při přesné shodě s validovaným lokálním snapshotem
klinických LR. Ostatní RNA evidence slouží k předvyplnění PVS1 RNA revize; síla
a body vzniknou až po úplné odborné kontrole v manuálním DAGu.
Ostatní uvedené kódy závisejí na datech, která nelze bezpečně odvodit pouze z
HGVS varianty.

Strukturovaná manuální část dále podporuje:

- PS3 a BS3 pro funkční evidenci mimo Table 9 po úplné odborné kontrole
  kalibrace podle stejných VCEP specifications; pro oba kódy je ve v1.2
  použitelná pouze síla Strong,
- PP4 a BP5 z variantově specifického combined clinical LR,
- PVS1 RNA pro další publikovanou nebo komplexní RNA evidenci, kterou nelze
  jednoznačně vyhodnotit z úplné ST2 a Table 4,
- BP7 RNA,
- PVS1 pro iniciační kodon,
- PS1 pro stejný splice efekt.

Formuláře PS3 a BS3 předvyplní identitu varianty, proteinový následek, typ
varianty, referenční transkript, dostupný SpliceAI kontext a informaci, zda už
Table 9 stejné kritérium přidělila. Formuláře PP4 a BP5 předvyplní dostupný
kandidátní LR, zdrojové balíky a typy klinické evidence, pokud automatický
provider zastavil bodování kvůli neověřené nezávislosti. Předvyplnění samo
kritérium nepovolí. Sílu i úplnost záznamu kontroluje backend a již automaticky
přidělené kritérium nelze započítat podruhé.

Manuálně doplněná kritéria vytvářejí oddělený amended working result. Původní automatická Module 1 klasifikace zůstává zachována.

## 5. Postup klasifikace

Po normalizaci vstupu vytvoří backend `ClassificationRequest` a předá jej
produkčnímu grafu `4.4.0-pvs1-rna-resolution`. `main.py` klasifikační zdroje přímo
nevolá. Provider uzly grafu získají:

- souřadnice GRCh37 a GRCh38,
- SpliceAI pro hodnocenou variantu a potřebné kandidátní PS1 reference,
- BayesDel_noAF a informační AlphaMissense,
- gnomAD,
- ENIGMA Table 9,
- přesná alelová PVS1 RNA rozhodnutí z Table 4 a schválené assertions z
  checksumovaného ERepo registru,
- combined clinical LR,
- exonovou CNV evidenci,
- kurátorovanou informaci o důležitém reziduu,
- podklady proteinového PS1.

Nezávislé providery běží paralelně. Každý vrací typovaný `EvidenceItem` se stavem,
důvodem a provenance. `EvidenceBundle` vznikne až po dokončení provider vrstvy.
Nedostupná hodnota zůstává `UNAVAILABLE` a nepřevádí se na nulu ani na negativní
výsledek pravidla. Živé ClinVar a ClinGen ERepo jsou pouze externí porovnání a
nejsou vstupem klasifikace. Samostatný lokální ERepo PVS1 RNA registr je
validovaný klasifikační zdroj a jeho verze i checksum se ukládají do auditu.

Před vydáním výsledku proběhne centrální kontrola úplnosti v
`backend/services/classification_completeness.py`. Kontrola je závislá na
skutečné větvi varianty:

- Figure 1A vyžaduje úspěšný SpliceAI výsledek hodnocené varianty a všech
  potřebných kandidátních PS1 referencí,
- běžná populační větev vyžaduje dokončený lookup obou gnomAD datasetů
  uvedených v aktivní policy,
- indely v rozsahu Appendix G vyžadují dokončené strukturální populační
  rozhodnutí,
- missense nebo in-frame varianta uvnitř funkční domény vyžaduje BayesDel_noAF,
  pokud SpliceAI samo neukončilo větev hodnotou alespoň 0,2.
První chybějící povinný vstup ukončí požadavek bez klasifikace a vrátí zdroj,
stav, důvod a informaci, zda má opakování smysl. Platné `absent`,
`filtered_record`, výsledek pod prahem a explicitní `not_applicable` nejsou
selhání zdroje. PM2 coverage je měřena přímo na genomovém rozsahu alely `REF`.
Bez úplného pokrytí tohoto rozsahu v obou požadovaných datasetech se PM2
nepřidělí.

Founder kontrola rozlišuje pozitivní shodu `pathogenic_founder`, negativní
výsledek konkrétního screeningu `not_listed` a technicky nedostupný nebo
nevalidní snapshot. Pozitivní shoda BA1 a BS1 vyloučí. `not_listed` neblokuje
jinak splněné populační kritérium a není vydáváno za obecný závěr o founder
statusu. Technické selhání screeningu BA1 a BS1 zablokuje.

Kritéria se po sestavení evidence vyhodnocují v tomto logickém pořadí:

1. kontrola vstupu, reference a proteinového následku,
2. souřadnice GRCh37 a GRCh38, pokud má varianta jednoznačně definovatelnou
   genomovou alelu,
3. gnomAD a BA1,
4. Table 9 pro PS3 a BS3,
5. Table 4 pro PVS1 a PM5 PTC,
6. lokální snapshot klinických LR pro PP4 nebo BP5,
7. proteinové PS1,
8. PP3 a BP4,
9. BP7,
10. BP1,
11. klasifikační kombinace.

Exonové delece a duplikace s neurčitými breakpointy nepokračují do
souřadnicového resolveru, SpliceAI ani BayesDel. Tyto služby vyžadují konkrétní
genomovou alelu a jejich použití na intervalový exonový zápis by nebylo
interpretovatelné. PVS1 se pro takovou variantu vyhodnotí přímo z ENIGMA Table 4.

BA1 ukončí klasifikaci jako Class 1. Po dokončeném populačním rozhodovacím stromu
a aplikaci BA1 už kontrola úplnosti nevyžaduje SpliceAI ani BayesDel, protože tyto
prediktory nemohou změnit samostatnou benigní klasifikaci BA1.

Pokud jsou všechna aplikovaná kritéria pouze v jednom směru, používají se kombinace ENIGMA VCEP v1.2 Table 3. Samotný součet bodů v tomto případě neurčuje třídu. Tavtigian 2020 je bodový systém a pro evidenci pouze jedním směrem se v ARIANE nepoužívá.

Jedno Very Strong benigní kritérium postačuje podle klasifikačního textu ENIGMA
pro Likely Benign. Jedno Strong benigní kritérium postačuje pouze tehdy, pokud
konkrétní záznam kritéria auditovatelně dokládá více příspěvků evidence. Tato
vlastnost není odvozena z názvu kódu:

- BP1 Strong je způsobilé po úplném průchodu Figure 1A, protože kombinuje typ
  varianty, polohu vůči funkční doméně a negativní splice predikci.
- BS4 Strong je způsobilé pouze při nejméně dvou doložených a nezávisle
  identifikovaných segregačních LR příspěvcích.
- BP5 Strong je způsobilé pouze při nejméně dvou zaznamenaných LR příspěvcích
  ze dvou klinických typů evidence.
- Chybějící nebo neúplná provenance znamená, že samotné Strong kritérium
  nestačí na Likely Benign. Síla kritéria ani jeho body se tím nemění.

Pokud se Strong kritérium kombinuje s další benigní evidencí podle Table 3,
platí běžné kombinace Table 3 bez ohledu na tuto výjimku pro jediné Strong.
Při mixed evidence se použije druhý klasifikační postup a bodový systém spolu
s níže popsanou publikační brzdou pro automatický výsledek.

Příklad: PVS1 Very Strong bez dalšího kritéria zůstává Class 3, protože nesplňuje kombinaci pro Likely Pathogenic.

Síly patogenní evidence se při použití Table 3 vyhodnocují monotónně. Kritérium
Very Strong může splnit požadavek na další Strong kritérium. Dvě nezávislá Very
Strong kritéria proto vedou k Class 5. Silnější evidence nesmí snížit třídu, které
by bylo dosaženo se stejným kritériem na úrovni Strong. Regresním příkladem je
BRCA1 c.4676-1G>A s PVS1 Very Strong a PP4 Very Strong.

Stejná monotónní zásada platí pro benigní směr pouze tehdy, dokud klasifikace
zůstává v jednom režimu, tedy uvnitř Table 3 nebo uvnitř bodového systému.
Testovací matice kontroluje přidávání a zesilování kritérií v rámci stejného
režimu. Nejde o globální záruku při přechodu mezi oběma postupy.

Pokud jsou současně přítomna patogenní i benigní kritéria, nastává druhý klasifikační postup ENIGMA. V tomto případě se používá bodový systém Tavtigian 2020:

| Součet | Třída |
| ---: | --- |
| 10 a více | Class 5, Pathogenic |
| 6 až 9 | Class 4, Likely Pathogenic |
| -1 až 5 | Class 3, VUS |
| -6 až -2 | Class 2, Likely Benign |
| méně než -6 | Class 1, Benign |

Následná metodická odpověď VCEP upřesnila, že automatická ne-VUS klasifikace
smíšené evidence vyžaduje nejméně dva různé kódy ve směru výsledné třídy.
Bodový systém se vždy vyhodnotí, ale při jediném patogenním kódu se Class 4 nebo
Class 5 nepublikuje a při jediném benigním kódu se nepublikuje Class 1 nebo
Class 2. Výsledek zůstane VUS a vyžaduje odbornou diskusi. BA1 zůstává
samostatnou stand-alone výjimkou.

Například `PVS1 Very Strong + BP7 Supporting` má bodový součet `8 - 1 = 7`, ale
jen jeden patogenní kód, a proto zůstává VUS. Přidání dalšího nezávislého
patogenního Supporting kódu vytvoří dva kódy v patogenním směru; součet 8 bodů
pak lze publikovat jako Likely Pathogenic. Stejná brzda se zrcadlově používá pro
benigní směr.

Výsledek s protichůdnými směry obsahuje barevný pruh `Mixed evidence`. Pruh
uvádí bodovou metodu, publikační brzdu a nutnost expertní revize. Odkazuje přímo
na verzovaný dokument [ENIGMA Specifications v1.2](https://cspec.genome.network/cspec/File/id/11e62fec-23b0-4a3e-b2df-751855301746/data), část `Classification Methods`, druhý postup. Rozbalovací technický detail zvlášť ukazuje součet patogenních bodů, benigních bodů a celkový výsledek.

ENIGMA v úvodní poznámce Specifications v1.2 upozorňuje, že pravidla nemusí
spolehlivě odlišit varianty se středním rizikem nebo sníženou penetrancí. Rozpor
mezi více typy evidence má vést k dalšímu zkoumání snížené penetrance nebo
částečného účinku na funkci či splicing. ARIANE proto při souběhu funkčního PS3
a benigního klinického LR BP5 zobrazí upozornění k expertní revizi. Samotný
konflikt není důkazem snížené penetrance a nemění kritéria ani výpočet třídy.

## 6. Oficiální ENIGMA tabulky

Oficiální zdroje jsou genově oddělené záznamy ClinGen CSpec pro ENIGMA BRCA1/2 VCEP v1.2.0, vydání 2025-01-09:

- BRCA1: [ClinGen CSpec GN092](https://cspec.genome.network/cspec/ui/svi/doc/GN092)
- BRCA2: [ClinGen CSpec GN097](https://cspec.genome.network/cspec/ui/svi/doc/GN097)

### 6.0 Kompletní veřejný prohlížeč tabulek

Oficiální balík obsahuje tři samostatné číselné řady, které se nesmějí zaměňovat:

- 9 Specification Tables;
- 17 Appendix Tables;
- 16 Supplementary Tables.

Všech 42 tabulek je reprodukovatelně převedeno do prezentačního souboru
`backend/data/enigma_reference_tables.json`. Generátor
`scripts/build_enigma_reference_tables.py` čte přímo checksumem ověřené DOCX a
XLSX soubory v `docs/enigma/v1.2/source`. U každé tabulky ukládá řadu, číslo,
název, části nebo listy, zdrojové řádky, vzorce buněk, identifikátor zdroje a
checksum. Obsah variant ani rozhodovací hodnoty se nepřepisují ručně.

Tento soubor slouží veřejnému prohlížeči a přesně vymezenému lookupu klinických
anotací z Appendix Table 11. Klasifikační kritéria dál používají menší účelové
runtime datasety s vlastními validačními kontrolami, například Table 4, Table 9,
ST2 a ST7. Rozhraní u každé tabulky rozlišuje přímý runtime lookup,
implementovanou definici pravidla, expertní revizi, kandidátní registr a
kalibrační nebo referenční podklad.

Prohlížeč tabulek řadí obsah podle role, nikoliv pouze podle dokumentu:

- `Used by ARIANE`, 15 tabulek: Specification Tables 1, 2, 3, 4, 7 a 9;
  Appendix Tables 3, 4, 9, 11, 14, 15 a 16; Supplementary Tables 2 a 7;
- `Expert review`, 4 tabulky;
- `Supporting and calibration`, 24 tabulek.

Označení `Used by ARIANE` zahrnuje přímé runtime lookupy, implementované definice
pravidel a schválené kandidátní registry. Neznamená, že se všech 15 tabulek při
každé klasifikaci načítá jako jeden obecný sešit. Každé pravidlo používá účelový
validovaný dataset nebo explicitní implementaci odpovídající příslušné tabulce.

Strukturovaný pohled zachovává hodnoty a vzorce, ale může zjednodušit sloučené
buňky a původní vzhled. Autoritativní vizuální podoba zůstává v odkazovaném
oficiálním dokumentu.

### 6.1 Table 4

Runtime soubor: `backend/data/enigma_table4.json`

Generátor: `scripts/build_enigma_table4_snapshot.py`

Obsah:

- 493 zdrojových řádků,
- 20 zdrojových sloupců,
- indexy exonových rozsahů,
- PTC pravidla,
- splice pravidla,
- pravidla exonových delecí,
- pravidla exonových duplikací.

Generátor zachovává původní řádky a zároveň vytváří oddělené runtime indexy.
Rozsah exonu se určuje z nejzazší dostupné kódující hranice, ne z hranice
funkční domény. Poznámky uvedené na samostatných řádcích se připojí k příslušné
akceptorové, donorové nebo exonové větvi. Přesný RNA řádek pro stejnou alelu má
přednost před obecným predikčním řádkem, oba zdrojové řádky však zůstávají
zachovány pro audit.

Generátor používá pojmenované sloupce a před zpracováním ověřuje hlavičku
workbooku. Datum snapshotu je explicitní součást revize a nezávisí na dni, kdy
se skript spustí. Runtime data se načítají pouze přes modul Table 4. Pravidlová
vrstva nečte ani nemění globální JSON objekt. Hodnocení PVS1 je rozděleno na
samostatné splice, PTC, deleční a duplikační větve se společným veřejným
vstupem. Tyto moduly jsou součástí pravidelné typové kontroly.

Regresní matice znovu sestaví snapshot z původního workbooku a porovná všechny
runtime sekce. Dále projde 575 jedinečných splice alel, 48 PTC exonových
pravidel, 50 delečních pravidel, 100 duplikačních uspořádání a oba iniciační
kodony přes stejné lookup funkce, které používá klasifikace.

### 6.2 Table 9

Runtime soubor: `backend/data/enigma_table9.json`

Generátor: `scripts/build_enigma_table9_snapshot.py`

Obsah:

- 4 731 řádků,
- 14 zdrojových sloupců,
- PS3 a BS3 přiřazení,
- publikované splice výsledky,
- revidované SpliceAI hodnoty,
- 437 revidovaných řádků bez aplikovaného PS3 nebo BS3.

### 6.3 Supplementary Table 7

Runtime soubor: `backend/data/st7_reference_set.json`

Generátor: `scripts/build_enigma_st7_snapshot.py`

Obsah:

- 773 variant,
- 28 zdrojových sloupců,
- prior a posterior probability,
- IARC třída,
- populační a referenční údaje.

P/LP missense záznamy ST7 se používají jako přijatý klasifikační základ
referencí pro proteinové PS1. Toto metodické rozhodnutí bylo potvrzeno odbornou
konzultací 7. září 2026. Automatický stav `eligible` dále vyžaduje úplnou
kontrolu známé splice evidence. SpliceAI reference i hodnocené varianty se
kontroluje při každém použití.

### 6.3.1 Supplementary Tables 2 a 3, PVS1 RNA a proteinové PS1

Úplný runtime soubor: `backend/data/enigma_st2_splice_evidence.json`

Generátor: `scripts/build_enigma_st2_splice_evidence_snapshot.py`

Obsahuje všech 220 variant a všech 11 zdrojových sloupců listu
`ST2 splicing dataset codes`. Ke každé variantě ukládá také všechny odpovídající
řádky z `ST3 Splicing refs`, celkem 383 řádků a 16 zdrojových sloupců. Soubor
zachovává čísla zdrojových řádků a checksum oficiálního Excelu. Používá se ke
kontrole známé RNA/splice evidence pro proteinové PS1 a k předvyplnění odborné
revize PVS1 RNA popsané v části 3.2.2.

ST2 shrnuje variantu a RNA výsledek. ST3 uvádí jednotlivé publikace, typ vzorku
nebo minigene assay a popsaný transkriptový výsledek. ARIANE tyto citace a PMID
automaticky vloží do formuláře PVS1 RNA. ST3 je auditní a dokumentační podklad.
Sama neurčuje kód, sílu ani body.
ARIANE nemá aktivní registr referencí pro splice PS1. Úplná ST2 se používá
jen jako definovaný zdroj známé RNA/splice evidence. Samotná přítomnost záznamu
v ST2 nepřiděluje PS1 splice ani nepředvyplňuje jeho sílu. Pro pohodlnější
manuální revizi API přímo z úplné ST2 vybere řádky s multifaktoriální třídou
4 nebo 5 a zaznamenanou aberantní splice událostí. Výběr předvyplňuje jen
zdrojová fakta. Potvrzení stejné události, srovnání síly predikce a větev
Appendix J/Table 17 zůstávají povinnou manuální kontrolou.

ST2 sama nestačí k automatickému přidělení splice PS1. ENIGMA navíc vyžaduje:

- referenční P/LP klasifikaci vytvořenou podle VCEP specifications,
- přesně stejnou splice událost u hodnocené a referenční varianty,
- podobně silnou nebo silnější splice predikci u hodnocené varianty,
- správnou větev Appendix J/Table 17 podle polohy obou variant v donorovém nebo
  akceptorovém motivu,
- zahrnutí výchozího výsledku PP3 nebo PVS1 hodnocené varianty do rozhodnutí
  podle Table 17,
- u exonické varianty kontrolu souběžného proteinového následku.

Předvyplnění ze ST2 proto ponechává potvrzení stejné události, srovnání predikcí
a sílu PS1 nevyplněné.

Registr proteinových referencí:
`backend/data/ps1_protein_reference_registry.json`.
Generátor: `scripts/build_ps1_protein_reference_registry.py`.

Registr obsahuje 85 P/LP missense referencí z aktuálních ERepo v1.2 assertion a
ST7. Aktuální sestavení obsahuje 63 záznamů `eligible` a 22 `excluded`.
Neúplný, poškozený nebo se zdrojovými snapshoty neshodný registr zastaví start
aplikace.

Povolené klasifikační zdroje registru jsou:

- oficiální P/LP reference ENIGMA ST7 v1.2 jako přijatý klasifikační základ;
- aktuální ENIGMA BRCA1/2 VCEP v1.2 assertions z checksumovaného lokálního
  snapshotu ClinGen Evidence Repository;
- úplné lokální reklasifikace podle deklarované verze ENIGMA VCEP pravidel,
  jasně označené jako lokální.

Lokálně kurátorované reference mimo ERepo a ST7 se udržují ve zdrojovém souboru
`backend/data/ps1_protein_reference_extensions.json`. Generátor jej sloučí se
ST7. Validátor u oficiální assertion vyžaduje organizaci, identifikátor
assertion, verzi pravidel a datum přístupu. U lokální reklasifikace vyžaduje
posuzovatele, datum, verzi pravidel a identifikátor evidenčního záznamu.

ClinVar bez expert-panel assertion, CANVarUK, BRCA Exchange, jednotlivá studie
ani predikce samy o sobě nejsou přípustným klasifikačním základem `eligible`
reference. Mohou sloužit k nalezení kandidáta nebo jako podklady následné úplné
VCEP reklasifikace.

Registr obsahuje 26 aktuálních P/LP missense assertion ERepo v1.2 a 60 P/LP
missense záznamů ST7; jedna reference je v obou zdrojích. Známá RNA evidence
se kontroluje proti úplné Table 9 a úplným ST2 a ST3. SpliceAI skóre není součástí
registru. Při použití PS1 se vypočítá na požádání pro hodnocenou i referenční
variantu stejnou verzovanou službou. Transkript a normalizovaný proteinový
následek se vážou na kanonické ENIGMA RefSeq transkripty. Registr ukládá
checksum ERepo registru a jeho metadat, ST7, Table 9, společného snapshotu
ST2/ST3 i kurátorovaného extension souboru.

Každý záznam ukládá také podklad proteinového mechanismu. Ze 40 současných
`eligible` referencí má 35 PS3 Strong funkční evidenci v Table 9. U pěti je
podkladem patogenní missense klasifikace spolu s absencí predikovaného a
potvrzeného splice efektu. Nový externí nebo lokálně reklasifikovaný záznam musí
mít odpovídající mechanismus výslovně kurátorovaný.

Nález způsobilé ERepo nebo ST7 shody může přidělit PS1 až po splnění všech runtime
podmínek. Při chybějícím výsledku formulář předvyplní identitu reference,
proteinový následek, ST7 klasifikaci a zdroj, objektivní porovnání variant,
dostupná SpliceAI skóre a kontrolu definovaných RNA/splice zdrojů. Aktuální
VCEP assertion se čte z lokálního checksumovaného ERepo snapshotu. Běžná
ClinVar P/LP klasifikace ani počet hvězdiček stav `eligible` nevytvářejí.
Starší nebo v ERepo neversionovaná expert-panel assertion se zobrazí pouze jako
upozornění pro manuální revizi.

### 6.4 Velké exonové CNV

Runtime soubor: `backend/data/exon_cnv_evidence.json`

Zdrojový manifest: `data/sources/enigma/exon_cnv_evidence_manifest.json`

Generátor: `scripts/build_exon_cnv_evidence_snapshot.py`

Generátor stáhne celý oficiální `gnomAD-SV v2.1` BED pro GRCh37, ověří jeho
očekávanou velikost, ETag a SHA-256 a projde všechny záznamy. Seznam všech 50
exonů BRCA1/2 se generuje z úplné ENIGMA Table 4 a jejich GRCh37 kódující
intervaly z verzované souřadnicové mapy. Manifest neobsahuje c. notace variant
ani očekávaná kritéria. U každého exonu se ukládají všechny delece, které
zahrnují celý jeho kódující interval, zvlášť také shody s `FILTER=PASS`.

Za běhu se použije rozhodovací graf Appendix G: strukturované určení velikosti,
typ exonová delece, jednoznačná shoda na exon Table 4, dostupný ověřený interval,
velikost nad 50 bp
a nepřítomnost jak PASS, tak filtrované zahrnující delece. Teprve při splnění
všech kroků vznikne PM2 Supporting. Přesná shoda breakpointů se nevyžaduje.

Aktuální snapshot prošel 387 477 SV záznamů, z toho 169 635 delecí. Pro BRCA2
exon 10 nebyla nalezena žádná zahrnující delece, ani filtrovaná. SHA-256
zdrojového BED je
`c843ff53b4bf36c7f733cb08565860065b3b0189375d135e33db0886381598d8`.

Soubor neobsahuje funkční kritéria. PS3/BS3 se vyhodnocují odděleně a pouze z
ENIGMA Table 9.

### 6.5 Kontrola úplnosti při startu

Table 4, Table 9, ST7, úplný ST2 splice snapshot, PS1 registry a exon-CNV
evidence jsou povinné
runtime datasety. `backend/data_validation.py` kontroluje před spuštěním API:

- existenci a čitelnost JSON,
- verzi schématu,
- očekávaný počet řádků a sloupců,
- povinná pole,
- povolené kódy a síly,
- duplicity,
- konzistenci exonových odkazů.

Neúplná nebo poškozená povinná tabulka zastaví start aplikace.

### 6.6 Referenční balík pro HGVS normalizaci

Runtime adresář je `data/reference/panel/`. Obsahuje:

- výřez oficiálního `cdot 0.2.32` RefSeq GRCh38 releasu pro přesné transkripty
  `NM_007294.4` a `NM_000059.4`, uložený beze změny cdot schématu,
- NCBI transkriptové FASTA `NM_007294.4` a `NM_000059.4`,
- nezávisle stažené NCBI proteinové FASTA `NP_009225.1` a `NP_000050.3`,
- panelový manifest, metadata, URL zdrojů a SHA-256 každého souboru.

Builder `scripts/prepare_panel_reference_bundle.py` ověří checksum celého
zdrojového cdot releasu, přesný accession s verzí, gen, protein accession,
hranice CDS, iniciační a terminační kodon a nepřítomnost interního stop kodonu.
Překlad CDS musí být totožný s proteinem uvedeným v NCBI XML i s nezávisle
staženou proteinovou FASTA. Až potom builder vytvoří malý panelový výřez a znovu
jej načte přes `cdot.JSONDataProvider`.

Celý cdot RefSeq release není načítán za běhu. Měření ukázalo přibližně 2,57 GB
RAM na worker, což není přijatelné pro čtyřworkerové nasazení. Panelový výřez má
stejné schéma a je dohledatelný k přesnému zdrojovému releasu a checksumu.

Při startu aplikace se ověří všechny checksumy, accession, transkriptová politika
a připnuté verze `hgvs` a `cdot`. Chybějící nebo změněný soubor zastaví start.
Provenance normalizace je součástí API odpovědi a ve veřejném výsledku je v
rozbalovací položce `Evidence details > Variant normalization`.

## 7. Předpočítaný coding SNV prostor

### 7.1 Soubor a rozsah

Index:

`data/precomputed/brca_module1_snv_classification_snapshot.index.json`

Metadata:

`data/precomputed/brca_module1_snv_classification_snapshot.metadata.json`

Snapshot obsahuje 47 547 coding SNV pro BRCA1 a BRCA2. Pro každou referenční pozici byly zahrnuty tři možné alternativní báze.

Rozdělení typů ve snapshotu:

| Typ | Počet |
| --- | ---: |
| initiation codon | 18 |
| missense | 35 241 |
| synonymous | 9 891 |
| nonsense | 2 397 |

Každý záznam obsahuje zejména:

- gen a `c.` notaci,
- `p.` notaci,
- typ varianty,
- GRCh37 a GRCh38 souřadnice,
- historické SpliceAI skóre pouze pro audit původního snapshotu, nikoli pro runtime klasifikaci,
- souhrn gnomAD,
- předpočítaná kritéria a třídu z okamžiku vytvoření snapshotu.

### 7.2 Použití za běhu

Runtime používá snapshot pro:

1. nezávislou kontrolu sekvenčně odvozené `p.` notace,
2. kontrolu referenční báze coding SNV,
3. lokální převod coding SNV na GRCh37 a GRCh38,
4. přístup k pomocným datům bez převzetí staré klasifikace nebo starého SpliceAI skóre.

Runtime nepřebírá předpočítanou finální třídu ani seznam kritérií jako hotový výsledek dotazu. Po kontrole vstupu se kritéria znovu vyhodnotí aktuální implementací a aktuálně načtenými runtime datasety.

Toto oddělení umožňuje použít stabilní souřadnice a nezávislou regresní kontrolu
bez zmrazení proteinového překladu nebo celé klasifikace na verzi snapshotu.

### 7.3 Stav a omezení

Metadata označují snapshot jako `snapshot_not_authoritative`. Všech 47 547
proteinových následků bylo znovu zkontrolováno připnutým lokálním HGVS enginem.
Původní zjednodušené následky 18 variant iniciačního kodonu a 15 stop-loss
variant byly nahrazeny kanonickými tvary, například `p.(Met1?)` a
`p.(Ter1864ArgextTer39)`. Reprodukovatelnou aktualizaci provádí
`scripts/refresh_snv_snapshot_protein_consequences.py`; úplný rozdílový audit
provádí `scripts/audit_hgvs_snapshot_consistency.py`.

Tento snapshot pokrývá coding SNV. Coding malé indely pokrývá samostatný snapshot
popsaný níže. Exonové CNV ani UTR varianty v něm nejsou. Přesné UTR SNV používají
samostatný transkriptový alignment snapshot popsaný v oddílu 9.2.

### 7.4 Normalizovaný snapshot malých indelů

Index:

`data/precomputed/brca_normalized_indel_snapshot.index.json`

Metadata:

`data/precomputed/brca_normalized_indel_snapshot.metadata.json`

Snapshot byl vytvořen z oficiálního BRCA Exchange release 70 ze dne 8. března 2026. Tento release opravil chybná GRCh37 mapování z předchozího release. Zdrojový soubor a výsledný index mají v metadatech SHA-256.

Obsahuje 16 511 jednoznačných malých indelů. Proteinový následek `p.?` zůstává neznámý a nepoužívá se ke kontrole vstupu ani k odvození frameshift nebo in-frame typu:

| Typ | Počet |
| --- | ---: |
| frameshift | 6 898 |
| deletion, proteinový následek neznámý | 4 252 |
| insertion, proteinový následek neznámý | 1 957 |
| duplication, proteinový následek neznámý | 1 897 |
| in-frame deletion | 810 |
| in-frame delins | 269 |
| in-frame duplication | 228 |
| in-frame insertion | 113 |
| delins, proteinový následek neznámý | 87 |

Každý záznam obsahuje vstupní aliasy a kanonickou `c.` notaci, `p.` následek, typ varianty, REF a ALT alely pro GRCh37 a GRCh38, referenční transkript, BRCA Exchange release, zdrojové databáze, CA ID a VRS ID, pokud byly dostupné.

Builder `scripts/build_brca_indel_snapshot.py` čte zdroj streamovaně. Přijímá pouze BRCA1 a BRCA2 na `NM_007294.4` a `NM_000059.4`, malé indely s uvedeným proteinovým následkem, včetně `p.?`, a oběma genomovými mapováními. Konfliktní záznamy se nevkládají. Alias sdílený více záznamy se z aliasového indexu odstraní a zapíše se do metadat. Přesná kanonická notace zůstává dostupná. Aktuální release obsahuje dva takové aliasy. Runtime při startu kontroluje status, počet záznamů a checksum indexu. Chybějící nebo poškozený snapshot zastaví start aplikace.

Za běhu standardní HGVS engine ověří a kanonizuje přesný `c.` zápis přímo proti
sekvenci. Snapshot poskytuje nezávislou kontrolní `p.` notaci, aliasy používané
pro genomický reverse lookup, externí identifikátory a lokální souřadnice.
Úplný audit 16 511 indelů nalezl 8 318 záznamů se známým a shodným proteinovým
následkem a 8 193 zdrojových záznamů s neznámým následkem. Do první skupiny
patří také 15 validních variant přes hranici exonů nebo UTR, které engine
zpracuje díky HGVS normalizaci přes anotované hranice. Nebyl nalezen žádný
konflikt známých následků.
Snapshot neurčuje výslednou klinickou třídu ani automaticky nepřidává kritéria.

## 8. SpliceAI výpočet na požádání

### 8.1 Závazný profil ENIGMA Appendix J

Strojově čitelný profil je v
`data/spliceai/enigma_v1_2_spliceai_profile.json`. Hodnoty jsou převzaté z
ENIGMA BRCA1/2 VCEP v1.2 Appendix J:

- GRCh38,
- maximální vzdálenost 10 000 bází,
- unmasked režim `mask=0`,
- anotace `basic`,
- referenční transkript genu,
- maximum z `DS_AG`, `DS_AL`, `DS_DG` a `DS_DL`,
- BP4 při maximu menším nebo rovném 0,10,
- bez PP3/BP4 při hodnotě větší než 0,10 a menší než 0,20,
- PP3 při maximu větším nebo rovném 0,20.

Profil zároveň vyžaduje uložení všech čtyř delta skóre a příslušných polí
`DS_*_REF` a `DS_*_ALT`. Oficiální Appendix v původním formátu, zdrojové URL a
checksum jsou v `docs/enigma/v1.2/`.

### 8.2 Provozní zdroj a runtime cache

ARIANE nepoužívá předpočítaný prostor všech variant genu jako klasifikační
zdroj. SpliceAI se vypočítá na požádání pro konkrétní variantu přes
nakonfigurovaný ENIGMA kompatibilní endpoint. Výsledek se uloží do runtime
cache:

- `${ARIANE_RUNTIME_CACHE_DIR}/spliceai_api_cache.json`,
- na Railway `${RAILWAY_VOLUME_MOUNT_PATH}/ariane-runtime-cache/spliceai_api_cache.json`.

Stejný runtime adresář obsahuje také `bayesdel_api_cache.json`. Tyto dvě
dynamické cache nejsou verzované v Gitu.
Načítají se před síťovým dotazem, takže dříve získaný výsledek zůstává dostupný
i při dočasném výpadku příslušného API. Klíč záznamu obsahuje identitu profilu.
Záznam s jiným profilem nebo neúplnou auditní stopou se nepoužije.

Veřejný výsledek obsahuje oddělený strukturovaný `spliceai_audit`. Hlavní klasifikace zůstává stručná a technické údaje jsou ve webovém rozhraní standardně sbalené pod položkou `Evidence details > SpliceAI`. Po rozkliknutí se zobrazí použité skóre, vybraný transkript, politika `reference_transcript`, skóre a transkript maxima přes všechny dostupné transkripty, delta pole, zdroj, GRCh38 dotaz a identifikátor cache záznamu. Stejná struktura se ukládá do auditní události dokončené klasifikace.

Zápis dynamické cache je atomický. Bez nakonfigurovaného runtime adresáře nebo
Railway volume se při lokálním vývoji používá neveřejný adresář
`.runtime-cache/` v kořeni projektu.

Souběžné dokončené SpliceAI výpočty se při zápisu slučují s nejnovější podobou
cache pod procesovým zámkem, takže si navzájem nepřepisují nové záznamy. Souběžné
dotazy na stejnou variantu jsou uvnitř jednoho aplikačního procesu sloučeny do
jednoho výpočtu. Meziprocesový zápis JSON cache podporovaný není, proto produkční
ARIANE nadále používá právě jeden aplikační proces.

### 8.2.1 Cache hotových automatických klasifikací

Každá úspěšná automatická Module 1 klasifikace se ukládá také do SQLite cache
`${ARIANE_RUNTIME_CACHE_DIR}/classification_results.sqlite3`. Výchozí doba
platnosti není časově omezená. Záznam přestane být použitelný při změně otisku
implementace nebo dat. Volitelný maximální věk lze nastavit proměnnou
`ARIANE_CLASSIFICATION_CACHE_MAX_AGE_SECONDS`. Cache lze úplně vypnout pomocí
`ARIANE_CLASSIFICATION_CACHE_ENABLED=0`.

Klíč neobsahuje jen variantu. Zahrnuje gen, referenční transkript, normalizovanou
c. a p. notaci, typ duplikace a otisk aktivní implementace. Otisk zahrnuje verzi
ARIANE, build revision, klasifikační engine, VCEP policy, zdrojový kód DAGu a
providerů a identity verzovaných runtime datasetů. Změna kterékoliv z těchto
složek vytvoří jiný prostor cache.

Otisk pokrývá všechny vrstvy, které mohou změnit automatické nebo amended
vyhodnocení: doménové typy, kontrakty, kritéria, policy, referenční data,
variant processing, providery, DAG, review a aplikační služby. Starý adresář
`backend/modules` není součástí aktivního otisku.

Cache není náhradní klasifikační zdroj. Záznam s jiným otiskem, prošlou dobou
platnosti, neplatným JSON nebo nesouhlasícím SHA-256 se nepoužije. Po takovém
miss se provede běžný provider DAG. Pokud provider selže, starý výsledek se
nevrátí. Selhání zápisu pomocné cache naopak nesmí změnit právě vypočtený
výsledek.

Do cache hotových klasifikací se neukládá výsledek varianty procházející
Figure 1A, pokud nemá úspěšně získané povinné SpliceAI skóre. Stejná kontrola
probíhá při čtení, takže ani starší neúplný záznam se nepoužije. Další dotaz
proto znovu spustí získání evidence. Výsledek varianty, pro jejíž automatickou
větev SpliceAI není potřeba, zůstává úplný a lze jej uložit.

Stejné pravidlo platí pro kandidátní referenční varianty proteinového PS1.
Pokud je pro hodnocenou variantu nalezen kandidát, musí být dostupný SpliceAI
výsledek hodnocené i referenční varianty. Neúplná kontrola reference nesmí vést
k výsledku bez PS1 ani k uložení takového výsledku do cache.

Manuální evidence a amended working result se do této cache neukládají. Patří
do verzovaných review records v `ARIANE_RUNTIME_DATA_DIR`.

Do dlouhodobé cache Module 1 se neukládá ani objekt `external` s živým srovnáním
ClinVar a ClinGen ERepo. Při cache hitu se toto read-only srovnání doplní znovu
z oddělené externí vrstvy. Změna externí databáze tak nemění původní automatickou
klasifikaci, ale současně nezůstává uzamčena ve starém klasifikačním záznamu.
Záznamy staršího schématu cache se bezpečně odmítnou a znovu vypočítají.

### 8.2.2 Evidence použití a statistiky

Každý pokus o klasifikaci vytváří samostatný řádek v
`${ARIANE_RUNTIME_DATA_DIR}/classification_usage.sqlite3`, a to i při cache
hitu nebo chybě. Záznam obsahuje čas, normalizovaný klíč varianty, gen,
referenční transkript, single nebo batch režim, stav výsledku, cache hit nebo
miss, výslednou třídu a body, dobu zpracování, verzi aplikace, VCEP policy a
otisk klasifikátoru. Neukládá p. notaci, volný text, IP adresu ani user-agent.

Bez přihlášení lze rozlišit pouze prohlížeče pomocí náhodného identifikátoru v
HttpOnly cookie. Tento identifikátor není ověřená totožnost člověka. Pokud
reverse proxy provede autentizaci, může ARIANE převzít účet z hlavičky uvedené v
`ARIANE_TRUSTED_USER_HEADER`. Proxy musí vstupní hlavičku od klienta odstranit a
nastavit vlastní hodnotu až po úspěšném přihlášení. Jinak by uživatel mohl
identitu podvrhnout.

Výchozí retenční doba statistických událostí je 365 dní a řídí ji
`ARIANE_USAGE_RETENTION_DAYS`. Databáze je součástí serverového backupu. Cache
hotových výsledků je nahraditelná a nezálohuje se. Administrátorský audit
zobrazuje počty hledání, cache hitů, chyb, nejčastější varianty a nejaktivnější
účty nebo prohlížeče.

### 8.3 Výpočet a selhání zdroje

Runtime endpoint je vlastní SpliceAI služba na `127.0.0.1:8082`, spuštěná z
image připnutého úplným SHA-256 digestem v profilu. Port není vystaven do veřejné
sítě. Služba používá `GENE_SET=basic`, nemá připojenou databázi a skóruje varianty
na požádání. Veřejný Broad endpoint není runtime ani záložní zdroj. Při změně
modelu, image, anotace nebo referenčního genomu vznikne nový profil a nový prostor
runtime cache.

Port 8081 na současném serveru používá issue tracker. Instalační skript proto pro
SpliceAI používá 8082. Jiný privátní port lze zadat pomocí `SPLICEAI_PORT`.
Instalace skončí před změnou služby, pokud je zvolený port obsazený jiným
procesem.

`scripts/server-ops/install-spliceai-service.sh` nejprve stáhne přesný digest a
spustí jej na dočasném lokálním portu. Skript
`scripts/validate_spliceai_service.py` ověří GRCh38, `distance=10000`, `mask=0`,
anotaci `basic`, přesný referenční transkript a úplná delta, REF a ALT skóre.
Konfigurace ARIANE se změní pouze po úspěšném ověření. Tag `latest` se v provozu
nepoužívá.

Produkční SpliceAI kontejner používá tři modelové procesy. Každý proces má
vlastní inicializaci TensorFlow. Instalační a restartovací kontrola proto spouští
tři validace souběžně. Model se tím načte a připraví ve všech procesech před
první klasifikací uživatele. Kontrola zároveň ověří, že souběžné požadavky
vracejí shodné referenční výsledky.

Aktivní digest byl sestaven 3. září 2026 a uvnitř image deklaruje SpliceAI
commit `7f36ca847e1b1885167dab79681dbb75c09c6743`. Referenční případy potvrzují
shodu delta, REF a ALT hodnot uváděných na tři desetinná místa s veřejným Broad
API. Starší image
z 3. července 2026 instaloval tehdejší nepřipnutou větev modelu a vracel starší
hodnoty uváděné na dvě desetinná místa. Do provozu se nepoužívá.

Dynamická API cache používá klíč obsahující ID závazného profilu. Staré runtime
záznamy proto nejsou znovu použity. I jednotlivá odpověď API musí výslovně
potvrdit GRCh38, vzdálenost 10 000 a `mask=0` a musí obsahovat kompletní delta,
REF a ALT pole. Jinak je skóre nedostupné. Chybějící skóre se nepřevádí na nulu
a nemůže vytvořit BP1, BP4 ani BP7.

Veřejný `spliceai_audit` je v hlavním výsledku sbalený pod
`Evidence details > SpliceAI`. Po rozkliknutí zobrazuje profil, vzdálenost,
maskování, sestavu, transkript, použitou delta hodnotu, všechna delta skóre,
REF a ALT hodnoty, zdroj, GRCh38 dotaz a cache klíč.

Lokální výpočet má jeden pokus s limitem 120 sekund a celý SpliceAI lookup má
vnější limit 135 sekund. Opakování stejného náročného výpočtu v rámci jednoho
webového požadavku není povoleno. Nesouhlas profilu, chybějící referenční
transkript a chybějící GRCh38 souřadnice se automaticky neopakují. Reverse proxy
dovoluje dokončení celého požadavku do 180 sekund.

Produkční služba používá jeden aplikační proces. Uvnitř něj mohou běžet nejvýše
dva souběžné SpliceAI požadavky. Lokální služba nepoužívá umělé prodlevy mezi
požadavky. Tím se limit neuplatňuje zvlášť v několika procesech. Úspěšný výsledek
se uloží do profilově vázané runtime cache.

Služba ARIANE vyžaduje samostatné zapisovatelné adresáře
`/var/lib/ariane/runtime-cache` a `/var/lib/ariane/runtime-data`. Restartovací
skript jejich konfiguraci doplní a odmítne spustit starou systemd definici,
která adresáře nezpřístupňuje nebo pouští více aplikačních procesů. Takový stav
by vypnul statistiky, obešel limit souběžných SpliceAI dotazů a umožnil souběžný
zápis několika procesů do stejné JSON cache.

Verzovaná referenční data v `backend/data` nejsou zapisovatelnou runtime cestou
systemd služby. Aplikační proces může zapisovat pouze do dedikovaných runtime
adresářů a logu; změna klasifikačních datasetů patří výhradně do deploymentu.

Pokud SpliceAI zůstane nedostupný pro missense, potvrzenou in-frame,
synonymous nebo relevantní intronickou variantu, automatická klasifikace se
ukončí jako nedostupná. Nevrátí třídu a nevytvoří cache záznam hotové
klasifikace. Dočasná síťová chyba má příznak `retryable=true`. Chybějící
souřadnice a odmítnutý nebo metodicky nevyhovující výsledek mají
`retryable=false`. Pro nonsense, frameshift, exonové CNV a další větve, které
SpliceAI pro automatickou klasifikaci nepotřebují, se síťový dotaz neprovádí.
Obecný 12sekundový limit ostatních externích lookupů se nemění.

Je-li nalezena kandidátní reference proteinového PS1, kontrola úplnosti zahrnuje
také její SpliceAI výsledek. Stav každé reference je součástí strukturovaného
auditu. Dočasné selhání reference se vrací jako opakovatelná chyba celé
klasifikace, protože jinak by dočasná nedostupnost mohla změnit přidělená
kritéria a výslednou třídu.

### 8.4 Priorita zdrojů

Používá se paměťová cache, profilově validovaná runtime cache a potom
lokální Broad kompatibilní výpočet. Každá
odpověď je přijata jen se stejnými parametry a úplnou auditní stopou. Neexistuje
fallback na předpočítaný prostor, starší parametry, první
dostupný transkript ani nulové skóre.

Před aktualizací se nový image eviduje jako kandidát a ověří mimo aktivní
službu. Požadována je shoda verzovaného validačního případu, klasifikačních
regresních testů a reprezentativní sady BRCA variant. Schválený digest se potom
zapíše do profilu. Změna checksumu profilu vyřadí staré runtime výsledky z
aktivního lookup pořadí bez jejich odstranění z auditních dat.

SpliceAI Lookup wrapper je distribuován pod MIT licencí. Profilovaný commit
SpliceAI používá GPLv3 pro zdrojový kód a CC BY-NC 4.0 pro modelové váhy. ARIANE
je v současné fázi bezplatný akademický vývojový nástroj. Před zpřístupněním
lokálního modelu pro použití v placené diagnostické službě je nutné vyjasnit
licenční rozsah s Illumina.

## 9. Souřadnice

### 9.1 Co znamená převod souřadnic

ARIANE potřebuje pro některé datové zdroje VCF-like alelu `chromosome`, `position`,
`REF` a `ALT` v GRCh37 nebo GRCh38. gnomAD v2.1.1 a MyVariant/BayesDel používají
GRCh37, zatímco gnomAD v3.1.2 a lokální SpliceAI data používají GRCh38.

Převod není prosté přičtení coding pozice ke genomové pozici. Musí respektovat:

- konkrétní verzi referenčního transkriptu,
- hranice exonů a intronů,
- orientaci genu; BRCA1 je na minus strand a BRCA2 na plus strand,
- normalizaci REF a ALT alely u inzercí, delecí a duplikací,
- rozdíly mezi GRCh37 a GRCh38.

Runtime proto nepoužívá aritmetický posun od jediné souřadnice ani vzdálenou
mapovací službu. SNV čte přímo z verzovaných map. U přesně popsaných malých
indelů může souřadnice deterministicky odvodit z per-base map popsaných níže;
výsledek vrátí pouze při úplném pokrytí intervalu a ověřitelné normalizaci.

### 9.2 Lokální souřadnicové zdroje

Coding SNV mají GRCh37 a GRCh38 ve verzovaném coding SNV snapshotu. Intronické
SNV do 50 bp od podporovaných exonových hranic používají rozšířenou lokální
souřadnicovou mapu. Její referenční báze pocházejí z UCSC Genome Browser
sequence API pro hg19 a hg38 a jsou navázány na stejné referenční transkripty
jako ostatní snapshoty. Normalizovaný indel snapshot zůstává validačním a
záložním zdrojem pro již známé varianty.

Přesné 5' UTR a 3' UTR SNV používají
`data/coordinates/brca_transcript_alignments.json`. Snapshot obsahuje úplné
exonové alignmenty schválených BRCA1 a BRCA2 RefSeq transkriptů pro GRCh37 a
GRCh38. GRCh37 alignmenty pocházejí z NCBI RefSeq annotation release
`GCF_000001405.25-RS_2024_09`, GRCh38 alignmenty z připnutého cdot balíku a
referenční báze z připnutého transkriptového FASTA. Runtime před použitím ověří
checksum dat, FASTA i délku a souvislost všech exonů. Projektor přijímá pouze
přesnou SNV se shodnou referenční bází; nejde o seznam konkrétních UTR variant.
Reprodukovatelný builder je
`scripts/build_brca_transcript_alignment_snapshot.py`.

Pro přesně popsaný coding nebo near-exon intronický indel sestaví resolver alelu
obecně z těchto dvou per-base map. Požaduje oba endpointy na stejném chromozomu,
souvislé pokrytí každé dotčené genomové báze, shodu explicitně uvedené
referenční sekvence a dostupný kontext pro VCF normalizaci. REF a ALT minimalizuje
a čisté inserce nebo delece posune do nejlevější genomové reprezentace. Tato
normalizace je podstatná zejména pro BRCA2 na plus strand; transkriptový HGVS
3′ zápis nemusí být totožný s levostranně normalizovaným gnomAD VCF ID.

Projektor není seznam povolených variant. Stejný algoritmus se použije pro
libovolný přesný indel uvnitř pokrytého coding a near-exon prostoru. Interval
přesahující lokální mapu, nesouvislý genomový interval, neověřitelná reference
nebo chybějící normalizační kontext vedou ke stavu `failed`.

Registr `data/coordinates/coordinate_sources.manifest.json` určuje zdroje, jejich
pořadí, datový formát, podporované geny, referenční transkripty a genomové
sestavy. Manifest i intronická mapa se při startu kontrolují proti checksumům.
Coding SNV a indel snapshoty mají vlastní povinnou kontrolu checksumu, počtu
záznamů a stavu validace. Manifest navíc připíná politiku obecné projekce
malých indelů, zdrojové mapy, maximální intronický offset, levostrannou VCF
normalizaci a omezení UTR projektoru na přesné SNV. Mutable coordinate cache se
nenačítá.

### 9.3 Chybějící souřadnice a další geny

Pokud variantu nelze odvodit z úplných lokálních per-base map ani nalézt v
registrovaném snapshotu, resolver vrátí stav `failed` a vysvětlení, že
souřadnicově závislá evidence nebyla vyhodnocena.
VariantValidator ani Mutalyzer se za běhu klasifikace nevolají. Chybějící
souřadnice se nenahrazují starým výsledkem z runtime cache ani prvním výsledkem
externí služby.

Další gen se připojuje datově. Jeho aktivace vyžaduje záznam v gene policy,
validovaný lokální souřadnicový zdroj pro deklarovaný referenční transkript a
obě požadované assembly a registraci tohoto zdroje v manifestu. Resolver ani
klasifikační DAG se kvůli novému genu nemění. Externí HGVS nástroje lze použít
při samostatném sestavení kandidátní mapy. Výstup se do produkčního manifestu
zařadí až po validaci, vytvoření metadat, checksumu a regresních testů.

Pro větší počet dalších genů bude dlouhodobě vhodnější lokální HGVS mapper s
genomovými sekvencemi a transkriptovými alignmenty pro GRCh37 i GRCh38. Současný
BRCA alignment snapshot řeší obecně UTR SNV, ale není plným genomovým mapperem
pro libovolné editace. Souřadnicový manifest odděluje rozhraní resolveru od
konkrétního způsobu mapování. Později tak umožní připojit lokální HGVS provider
bez změny klasifikačního DAGu.

Souřadnice jsou verzovaná vlastnost kombinace referenčního transkriptu,
genomového sestavení a normalizační politiky. Nemění se při každém dotazu, ale
musí se znovu validovat při změně kterékoliv z těchto částí.

## 10. gnomAD data

Runtime soubory jsou v `backend/data/gnomad/`.

- `gnomad_brca_frequency_snapshot.json`: frekvenční záznamy pro panel,
- `gnomad_brca_coverage_snapshot.json`: per-position coverage,
- `gnomad_panel_manifest.json`: verze zdrojů, intervaly a klasifikační politika.

Používané datasety a frekvenční data:

- gnomAD v2.1.1 exomes non-cancer na GRCh37,
- gnomAD v3.1.2 genomes non-cancer na GRCh38,
- samostatný per-position coverage snapshot.

Aktivní zdroje, jejich verze, GCS identity, panelové intervaly a genově
specifické frekvenční politiky jsou v
`backend/data/gnomad/gnomad_panel_manifest.json`. Intervaly ani prahy BA1, BS1
a PM2 nejsou zapsané jako globální konstanty v runtime. Samotné přidání
intervalu nesmí aktivovat nový gen.

Snapshot se sestavuje skriptem
`scripts/refresh_gnomad_panel_snapshot.py` přímo z oficiálních gnomAD Hail
Tables. Hail načte jen intervaly panelu včetně definovaného paddingu. Celý
genomový balík se nemusí kopírovat na lokální disk. Build používá anonymní
read-only přístup k veřejnému GCS bucketu a připnutou verzi Hail z
`requirements-data.txt`.

gnomAD v2.1.1 poskytuje non-cancer FAF95 přímo v poli `faf` oficiální Hail
Table. Builder načte hodnoty pro `afr`, `amr`, `eas`, `nfe` a `sas` a uloží
jejich maximum.

gnomAD v3.1.2 poskytuje pro non-cancer subset populační AC a AN, ale neposkytuje
hotové subsetové FAF95. Builder proto používá přímo
`hail.experimental.filtering_allele_frequency` nad oficiálními non-cancer AC a
AN. Výpočet probíhá uvnitř Hail, nikoli vlastní numerickou implementací v
ARIANE. Použije se jednostranný 95% Poissonův interval a pět ENIGMA
non-founder populací.

FAF95 vrácené gnomAD Browser API není subsetově specifické. API vrací stejnou
hodnotu pro hlavní, non-cancer i controls-and-biobanks dataset. Tato hodnota se
proto nepoužívá jako non-cancer FAF95. API se nepoužívá ani jako frekvenční
fallback.

Coverage se při stejném buildu obnovuje z oficiálních Hail coverage Tables pro
obě sestavy. Pro v2 se používá exome coverage release 2.1. Pro v3 se používá
genome coverage release 3.0.1, který používá také oficiální datová pipeline
gnomAD Browseru pro dataset gnomAD v3.

Každý záznam obsahuje FAF95 po populacích, maximum, populaci maxima, scope a
metodu. Obsahuje také AC a AN pěti skórovaných non-founder populací, příznak
jejich skutečné přítomnosti a oddělený kontext vyloučených skupin. V aktuálním
panelovém výřezu je 1 644 záznamů pozorovaných pouze ve vyloučených skupinách.
Metadata obsahují Hail URI, URL metadata objektu, ETag, GCS MD5/CRC32C,
generation, velikost, datum zdroje, počet záznamů a zákaz fallbacku na raw AF.
Frekvenční i coverage JSON obsahují SHA-256 kanonického obsahu a SHA-256
manifestu. Runtime při načtení kontroluje oba datasety, povolenou metodu FAF95,
scope, identity zdrojů, manifest a checksumy. Při selhání se cache nepoužije a
degradace se zobrazí uživateli.

Kontrola dostupných release nic sama neaktivuje:

```bash
python scripts/refresh_gnomad_panel_snapshot.py check-updates
```

Nový release vyžaduje kontrolu souladu s pravidly ENIGMA, porovnání výsledků a
schválení regresních testů. Aktivní release se nemění pouze proto, že se v
bucketu objevil novější adresář.
Kontrola navíc sestaví cestu ke stejnému small-variant sites Hail Table produktu
a ověří jeho dostupnost. gnomAD 3.1.3 je například release tandemových repetic,
nikoli náhrada small-variant dat 3.1.2, a proto se jako použitelná aktualizace
nehlásí.

Obnova v samostatném datovém prostředí:

```bash
pip install -r requirements-data.txt
python scripts/refresh_gnomad_panel_snapshot.py refresh
python scripts/refresh_gnomad_panel_snapshot.py validate
```

Obnova pomocí připnutého Docker image:

```bash
docker run --rm -v "$PWD:/workspace" -w /workspace \
  hailgenetics/hail:0.2.137 \
  python3 scripts/refresh_gnomad_panel_snapshot.py refresh
```

Builder nejprve vytvoří pracovní exporty. Runtime JSON nahradí atomicky až po
úspěšné validaci obou frekvenčních datasetů, obou coverage datasetů a checksumů.
Starý `scripts/build_gnomad_v3_brca_snapshot.py` je ponechán jen pro audit
předchozí numerické implementace a nesmí publikovat runtime data.

BA1 a BS1 vyžadují průměrnou hloubku alespoň 20. PM2 vyžaduje prokázanou
nepřítomnost v obou požadovaných non-cancer datasetech a průměrnou hloubku
alespoň 25. Samotná absence varianty v JSON není dostačující. PM2 se nepoužívá
pro malé indely do 50 bp. Pro větší varianty se použije pouze příslušná
strukturální větev Appendix G, kterou runtime aktuálně podporuje pro úplné
exonové delece.

Coverage lookup agreguje všechny pozice genomového rozsahu `REF`. ENIGMA v1.2
nepředepisuje flanking okno, proto se okolní báze mimo vlastní variantu
nepřidávají. Jde o měření hloubky přímo na lokusu varianty. Tato definice je
uvedena v diagnostických polích jako
`coverage_scope: variant_reference_span`. Pro SNV je výsledek shodný s mean
depth na lokusu, který zobrazuje gnomAD. Pro vícebázový rozsah musí být v cache
všechny pozice. Naměřená hloubka a její klasifikační způsobilost jsou oddělené
údaje. Pole `measurement_passes_threshold` popisuje pouze číselný výsledek.
Pole `classification_compatible` určuje, zda lze daný coverage zdroj použít pro
kritérium. Metoda `variant_reference_span` má stav
`approved_variant_locus_measurement` a může při splnění ostatních podmínek
založit PM2 Supporting.

### 10.1 Otevřené implementační body

Souhrnný a průběžně udržovaný seznam je v
[`open_methodological_and_data_tasks.md`](open_methodological_and_data_tasks.md).

1. ENIGMA zakazuje BA1 a BS1 u dobře doložených patogenních founder variant,
   ale neposkytuje jejich úplný strojově čitelný seznam. Lokální kurátorovaný
   soubor proto obsahuje pouze varianty s doloženým zdrojem. Nepřítomnost
   varianty v tomto souboru sama o sobě nedokazuje, že nejde o founder variantu.
   Pozitivní shoda má stav `pathogenic_founder` a BA1 nebo BS1 vyloučí. Stav
   `not_listed` znamená pouze to, že verzovaný screen nenašel známou výjimku.
   Není to obecné tvrzení o founder statusu a neblokuje jinak splněné BA1 nebo
   BS1. Nedostupný nebo nevalidní screen kritérium zablokuje.
   Rozšíření seznamu musí obsahovat kanonickou HGVS notaci, používaný transkript,
   founder populaci, tvrzení o patogenitě, zdroj, datum přístupu a checksum.

2. Nezávislý validační soubor očekávaných ENIGMA klasifikací se připravuje
   externě. Po jeho získání musí být připnuta verze a původ každého záznamu,
   oddělena automatizovatelná a manuální evidence a porovnána nejen výsledná
   třída, ale také kritéria, síly a rozhodovací cesta. Interní regresní testy
   tento nezávislý validační krok nenahrazují.

### 10.2 Kompatibilita coverage pro gnomAD v3

Frekvenční data ARIANE pocházejí z gnomAD v3.1.2. Oficiálně veřejně dostupná
genomová coverage tabulka pro GRCh38 je však označena jako gnomAD r3.0.1.
gnomAD v3.1 následně přidal 4 598 vstupních gVCF a výsledný callset obsahuje
76 156 genomů.
Release v3.1.2 opravil některé genotypy a frekvence, ale samostatnou coverage
tabulku v3.1.2 neuvolnil.

Použitá r3.0.1 coverage je oficiální gnomAD produkt a jediná veřejně
distribuovaná genome coverage tabulka pro řadu v3. Oficiální implementace
`gnomad_methods` ji nadále uvádí jako aktuální genome coverage resource a
používá ji také při anotaci pozdějších GRCh38 genome frequency releases.
ARIANE ji proto používá jako klasifikačně způsobilý oficiální coverage zdroj.
Zdroj a verze se vždy zobrazují v auditu a nesmí být přepsány na
`v3.1.2 coverage`. Podklady:

- [gnomAD v3.1 release](https://gnomad.broadinstitute.org/news/2020-10-gnomad-v3-1-new-content-methods-annotations-and-data-availability/),
- [gnomAD v3.1.2 minor release](https://gnomad.broadinstitute.org/news/2021-10-gnomad-v3-1-2-minor-release/),
- [oficiální gnomAD resource bindings](https://github.com/broadinstitute/gnomad_methods/blob/main/gnomad/resources/grch38/gnomad.py),
- `gs://gcp-public-data--gnomad/release/3.0.1/coverage/genomes/gnomad.genomes.r3.0.1.coverage.ht`.

### 10.3 Přidání dalších genů

Builder gnomAD umí načíst libovolný počet genových intervalů z položky
`targets` v manifestu. To samo o sobě nestačí k povolení klasifikace dalšího
genu. Manifest používá schéma 2. Každá položka `targets` musí explicitně
odkazovat přes `classification_policy_id` na aktivní politiku. Žádná politika
se nedědí automaticky a samotný interval nestačí. BRCA1 a BRCA2 nyní explicitně
odkazují na `enigma_brca_v1_2`. Runtime čte z této politiky prahy, síly, body,
požadované datasety, populační skupiny, pokrytí a vyloučené typy variant.
Rozsah této politiky je výslovně `gnomad_frequency_criteria_only`: manifest
definuje BA1, BS1 a PM2, nikoli ostatní VCEP kritéria. Ta musí mít pro nový gen
samostatnou implementaci a validaci a z BRCA1/2 se nikdy nedědí.
Politika navíc obsahuje uzavřený seznam `applicable_genes`. Pokus připojit
například nový gen k `enigma_brca_v1_2` builder i runtime odmítnou.

Politika dalšího genu musí určit:

- VCEP a přesnou verzi pravidel,
- referenční transkript s verzí,
- intervaly GRCh37 a GRCh38,
- povolené gnomAD release, callsety a populační skupiny,
- prahy BA1, BS1 a PM2 včetně požadavků na pokrytí,
- pravidla pro founder varianty a zdroj jejich kurátorovaného seznamu,
- kritéria, která se pro daný gen nesmějí automatizovat.

Builder odmítne cíl bez aktivní politiky, bez referenčního transkriptu nebo bez
provenance VCEP. Runtime pro neznámý gen nebo neshodnou politiku vrátí stav
`policy_unavailable` a nepoužije BA1, BS1 ani PM2. BRCA politika se na nový gen
nikdy nepřenese jako fallback.

Nový gen se nesmí aktivovat pouhým přidáním intervalu. Aktivace vyžaduje nový
datový build, validační matici pro daný gen, kontrolu všech gene-specific
tabulek a explicitní povolení genu v API a uživatelském rozhraní. Do té doby
zůstávají jedinými povolenými geny BRCA1 a BRCA2.

### 10.4 Výsledek auditu gnomAD proti ENIGMA v1.2

| Oblast | Stav |
| --- | --- |
| gnomAD v2.1.1 exomes non-cancer | Oficiální Hail data, připnutý zdroj a identita objektu |
| gnomAD v3.1.2 genomes non-cancer | Oficiální Hail data, připnutý zdroj a identita objektu |
| FAF95 pro v2 | Oficiální hodnoty z Hail tabulky |
| FAF95 pro v3 non-cancer | Výpočet oficiální Hail funkcí z oficiálních AC a AN, bez náhradní metriky |
| Populace pro skórování | AFR, AMR, EAS, NFE a SAS podle Appendix G |
| Founder a ostatní vyloučené populace | Uloženy odděleně jako auditní kontext, nevstupují do FAF95 maxima |
| BA1 a BS1 | Prahy, QC, hloubka a founder výjimka jsou v genově specifické politice |
| PM2 | Oba požadované datasety, hloubka 25, pouze povolené typy variant |
| Jediné outbred pozorování | Neinformativní, nevytváří BA1, BS1 ani PM2 |
| Raw AF a popmax AF | Pouze auditní kontext, nikdy fallback pro BA1 nebo BS1 |
| Runtime síťový fallback | Není implementován |
| Neúplný nebo starý snapshot | Odmítnut podle manifestu, provenance a checksumu |

Audit neumožňuje tvrdit, že jsou vyřešeny všechny interpretační nejasnosti.
Zůstávají tři explicitní omezení uvedená také přímo v manifestu: ENIGMA
neurčuje šířku coverage okna, veřejná v3 coverage je z release 3.0.1 a seznam
patogenních founder variant není v ENIGMA publikován jako úplný strojově
čitelný katalog. ARIANE tyto mezery nenahrazuje odhadem ani skrytým fallbackem.

## 11. BayesDel a AlphaMissense

BayesDel_noAF a AlphaMissense se získávají jedním dotazem nad genomovou variantou přes MyVariant.info a ukládají se do lokální cache.

Síťový adaptér MyVariant má dvacetisekundový HTTP timeout a aplikační obálka
čeká nejvýše 25 sekund. Tím aplikační timeout nemůže vrátit prázdný výsledek,
zatímco původní pracovní vlákno ještě dokončuje stejný dotaz a mění jeho stav.
Pokud přesto selže aplikační obálka, provider vytvoří lokální opakovatelný stav
`api_error`; nepřebírá pozdější stav ze sdílené cache.

Stav BayesDel je oddělen od úspěchu kombinovaného dotazu. Odpověď může obsahovat
AlphaMissense, ale ne BayesDel_noAF. V takovém případě je kombinovaná odpověď
platná, ale BayesDel má explicitní stav `no_score`, nikoli zavádějící `ok`.

Provider tento dotaz spouští pouze pro missense a proteinovou notací potvrzené
in-frame varianty. Pro nonsense, frameshift, synonymous, intronické, exonové CNV
a další větve mimo proteinovou část Figure 1A vrací explicitní stav
`not_applicable` a síťový dotaz neprovádí.

Do trvalé cache se ukládá pouze úspěšná anotace, stabilní nejednoznačný výsledek
nebo explicitní odpověď, že
varianta v MyVariant nebyla nalezena. Odpověď bez použitelného BayesDel_noAF,
včetně odpovědi obsahující pouze AlphaMissense, se považuje za opakovatelný
neúplný výsledek. Neukládá se a následující požadavek provede nový dotaz. Při
načtení cache se ignorují také starší prázdné a `no_score` záznamy. Ignorují se
i staré BayesDel záznamy bez verze politiky výběru, protože mohly vzniknout
výběrem maxima z několika rozdílných hodnot.

Skalární BayesDel_noAF hodnota se přijme jako jednoznačná variantní anotace.
Pokud MyVariant vrátí více hodnot, přijmou se pouze tehdy, když jsou všechny
číselně shodné. Rozdílné hodnoty bez explicitní vazby hodnoty na transkript
vrátí stav `ambiguous_transcript`; BayesDel se v takovém případě nepoužije pro
PP3 ani BP4. Seznam transkriptů vrácený samostatným polem dbNSFP se s hodnotami
nespojuje podle pořadí, protože API takovou indexovou vazbu negarantuje.

BayesDel se používá pouze v rozhodovacích větvích PP3 a BP4 popsaných výše. AlphaMissense se vrací jako doplňující anotace a samo o sobě nevytváří samostatné ENIGMA kritérium.

Selhání služby, chybějící GRCh37 souřadnice nebo nenalezená anotace mají odlišné stavové kódy. Důvod se zobrazí v diagnostice. Chybějící BayesDel nemůže být nahrazen předpokládanou hodnotou.

## 12. ClinVar a ClinGen

Živé ClinVar a ClinGen ERepo se používají pro externí srovnání a auditní
kontext. Pro proteinové PS1 se aktuální ENIGMA BRCA1/2 VCEP v1.2 assertion čte
z úplného checksumovaného lokálního ERepo snapshotu. Celková klasifikace
varianty se automaticky nepřičítá jako samostatné ACMG nebo ENIGMA kritérium;
může být pouze klasifikačním základem referenční varianty v přesné větvi PS1.

ClinVar review stars nejsou zdrojem způsobilosti. Tříhvězdičková starší ENIGMA
assertion a ERepo záznam bez explicitně uvedené v1.2 assertion method se
zobrazí s upozorněním a automaticky se nepoužijí.

Pro novější ERepo PVS1 RNA assertions existuje úzce vymezená cesta přes lokální
registr. Záznam musí
odpovídat přesné c. HGVS v referenčním transkriptu, genu, příslušnému CSpec ID,
verzi 1.2.0, RNA mechanismu, konečné síle a publikované assertion. Nesplnění
kterékoli podmínky nepřidá body a vede k odborné revizi. Živá odpověď ERepo se
nikdy nepoužije jako tichý fallback za registr.

Pokud vyhledávání vrátí více kandidátů bez jednoznačné přesné shody, stav je `ambiguous`. Aplikace nevybere první ID.

## 13. Degradované datové zdroje a fail-closed chování

Povinné ENIGMA tabulky zastaví start aplikace, pokud jsou neúplné nebo nečitelné.

U ostatních zdrojů se degradace ukládá do centrálního registru a zobrazuje v
klasifikačním výsledku a `/api/health`. Hlášení centrálního registru obsahuje
komponentu a konkrétní důvod. Absolutní serverové cesty se pro uživatele
zkracují na tvar `…ariane/...`.

Podrobné odpovědi síťových resolverů, HTTP těla a výjimky se zapisují do
serverového logu. Veřejný klasifikační výsledek je neopakuje. Uživatel dostane
jedno stručné a akční shrnutí pro nedostupné souřadnice, ClinVar nebo ClinGen.
Tím se zachová auditovatelná technická příčina bez zveřejnění interních cest a
dlouhých odpovědí poskytovatelů.

Bez potvrzeného vstupu nebo bez dat požadovaných konkrétním pravidlem se dané kritérium nepoužije. Aplikace nesmí nahrazovat chybějící data nulou, fixture hodnotou, prvním nalezeným ID nebo ručním fallback slovníkem.

## 14. Audit a reprodukovatelnost

Každý předpočítaný dataset má být doprovázen metadaty obsahujícími alespoň:

- název a verzi datasetu,
- datum vytvoření,
- zdroj,
- referenční transkripty a genomová sestavení,
- počet záznamů,
- checksum,
- stav úplnosti,
- verzi nebo commit generátoru, pokud je k dispozici.

Změna oficiální ENIGMA verze, transkriptu, genomového sestavení, predikčního modelu nebo klasifikační logiky vyžaduje nové sestavení dotčených snapshotů a opakování regresních testů.

### 14.1 Regresní matice typů variant

Soubor `tests/test_variant_type_regression_matrix.py` udržuje explicitní regresní matici rozpoznávaných typů variant. První část ověřuje odvození normalizovaného typu pro nonsense, frameshift, missense, synonymous, intronickou SNV, canonical splice-site variantu, in-frame indel, exonovou deleci a duplikaci, iniciační kodon, stop-loss a obě UTR oblasti. `tests/test_utr_transcript_projection.py` navíc prochází každou referenční UTR pozici obou genů na GRCh37 i GRCh38, kontroluje referenční alelu a odděluje přesné UTR SNV od nepodporovaných UTR indelů. Samostatné testy produkční publikační brány ověřují, že rozpoznaný typ bez úplné automatické cesty nevede k VUS ani k uložení výsledku do cache.

Druhá část pro reprezentativní varianty kontroluje celý deterministický průchod Module 1 od typu varianty přes lokální tabulky a snapshoty po aplikovaná kritéria a výslednou třídu. Každý řádek obsahuje očekávaná i zakázaná kritéria. Tím se kontroluje nejen přítomnost správné větve, ale také nepřípustné přičtení kritéria z jiné větve, například PP3 u nonsense nebo frameshift varianty.

Synonymous varianty mají v matici obě ENIGMA větve. Varianta uvnitř funkční domény s potvrzeným SpliceAI nejvýše 0,1 vyžaduje BP4 a BP7 a nesmí dostat BP1. Varianta mimo funkční domény se stejným limitem SpliceAI vyžaduje BP1 Strong a nesmí současně dostat BP4 ani BP7. Pozitivním regresním případem pro BP1 je `BRCA1 c.306A>C p.(Ala102=)`.

RNA-dependent canonical splice-site a initiation-codon větve samostatně ověřují, že aplikace nevytvoří automatické PVS1 a místo něj vrátí doporučení ke strukturované manuální revizi. Matice nepoužívá živé externí služby. Používá verzované lokální ENIGMA tabulky a snapshoty, takže musí být deterministická.

### 14.2 Interakce funkční, RNA a predikční evidence

ARIANE nepoužívá plošné potlačení podle příznaku `has_functional_evidence`. Interakce se vyhodnocují podle mechanismu a hierarchie důkazů z ENIGMA v1.2 Figure 1A, Figure 1B, Figure 1C a Appendix E.

Přijaté PVS1 (RNA) nahrazuje slabší bioinformatické kódy pro stejný experimentálně potvrzený splice důsledek. Přijaté BP7 Strong (RNA) nahrazuje BP7 Supporting, ale podle Figure 1B obecně zachovává ostatní použitelné bioinformatické kódy. Před přijetím BP7 Strong (RNA) se samostatně kontroluje typ varianty a funkční doména. Missense varianta uvnitř ENIGMA funkční domény musí mít aplikované BS3. Podmínku může splnit automatické BS3 z Table 9 nebo úplný ruční BS3 záznam, u kterého backend ověřil ENIGMA VCEP kalibraci, patogenní i benigní kontroly, variantově specifický výsledek, zdroj a reviewera. Samostatný příznak nebo neúplný ruční záznam nestačí. PS3 nebo BS3 bez PVS1 automaticky nepotlačuje PP3, BP4, BP7 ani BP1, protože Figure 1C výslovně požaduje zachování relevantních bioinformatických kódů.

Kombinační regresní matice samostatně ověřuje nahrazení PP3, BP4, BP7 a BP1
při přijetí PVS1 RNA, nahrazení BP7 Supporting pomocí BP7 Strong RNA,
zachování použitelných BP1 a BP4 u benigní RNA větve a všechny směrové
kombinace PS3 nebo BS3 s PP3, BP4, BP7 a BP1. Konfliktní směry zůstávají ve
výsledku a vyžadují revizi. Shodné směry zůstávají jako auditní informace.
Samostatný test čtyř variant na posledním nukleotidu exonu ověřuje, že PS3
Strong pochází z Table 9, zatímco ST2 vede jen k nebodované revizi PVS1 RNA.

Každé nahrazení, zachovaná potenciální interakce nebo konflikt se vrací ve strukturovaném poli `evidence_interactions`. Ve webovém rozhraní je zobrazeno v rozbalovací části `Evidence interaction warnings`. Přesná matice je v `docs/evidence_interaction_matrix.md`.

Appendix Table 11 se používá jen pro variantově specifické klinické anotace.
Aktuálně z ní ARIANE deterministicky vybere záznam, který ENIGMA výslovně
označuje jako `Proven reduced penetrance allele`, tedy BRCA1 c.5096G>A
p.(Arg1699Gln). Ve výsledku se zobrazí `Variant with reduced penetrance`, odkaz
na Appendix Table 11 a publikace PMID 22889855 a 28490613. Anotace není
kritérium, nepřidává body a nemění třídu. Pokud by zdrojová tabulka změnila
sloupce nebo explicitní označení zmizelo, startup validace selže.

Související dokumenty:

- `docs/enigma_source_data_audit.md`,
- `docs/evidence_interaction_matrix.md`,
- `docs/manual_evidence_review.md`,
- `docs/vus_explanation_and_golden_cases.md`.

## 15. Architektura spuštění klasifikace

ARIANE používá typovaný DAG, který při chybě nevytvoří klasifikaci. Normalizace
vstupu probíhá samostatně před vyhodnocením evidence. Získání dat, rozhodnutí o
kritériích, řešení interakcí evidence, výsledná klasifikace a prezentace jsou
oddělené vrstvy.

Produkční klasifikaci provádí provider graf `ariane.vcep.classification`, verze
`4.4.0-pvs1-rna-resolution`. Starý sekvenční evaluator se v aplikační
cestě neimportuje ani nespouští. Produkční engine je pevně daný identifikátorem
`dag`; konfigurační volba a režimy `legacy`, `shadow` nebo fallback neexistují.

DAG používá typy `NormalizedVariant`, `EvidenceBundle`,
`CriterionFamilyResult`, `CriterionDecision` a `VariantAssertion`. Jednotlivé
rodiny pravidel nevkládají výsledky do společně mutovaného slovníku. Každá
vrací samostatný neměnný výsledek. Sloučení probíhá v uzlu pro interakce
evidence.

### 15.1 Produkční automatický graf

| Uzel | Úloha |
| --- | --- |
| `contract.classification_request` | Kontrola normalizovaného požadavku |
| `provider.coordinates` | Souřadnice GRCh37 a GRCh38 |
| `provider.spliceai` | SpliceAI pro schválený referenční transkript |
| `provider.bayesdel` | BayesDel_noAF a informační AlphaMissense |
| `provider.gnomad` | Populační frekvence a pokrytí |
| `provider.enigma.table9` | Lookup ve validovaném Table 9 datasetu, záznam verze a checksumu |
| `provider.enigma.table4_pvs1_rna` | Přesné alelové PVS1 RNA nebo N/A rozhodnutí z ENIGMA Table 4 |
| `provider.enigma.erepo_pvs1_rna` | Přesná PVS1 RNA assertion ze schváleného lokálního ERepo registru |
| `provider.enigma.st2_pvs1_rna` | Kurátorovaná ST2/ST3 evidence s Table 4 kontextem |
| `context.pvs1_rna` | Jediné rozlišení precedence ERepo, Table 4 a ST2 pro PVS1, SpliceAI a kontrolu úplnosti |
| `provider.clinical_lr`, `provider.exon_cnv`, `provider.protein_ps1` | Další klasifikační evidence |
| `contract.evidence_bundle` | Sestavení a kontrola typované evidence |
| `context.spliceai.provenance` | Použití konfigurovaného SpliceAI skóre a auditní porovnání s Table 9 bez přepsání výsledku |
| `rule.population_frequency` | BA1, BS1 a PM2 z předané gnomAD evidence |
| `rule.exon_cnv.population` | Populační větev pro exonové delece a duplikace |
| `rule.functional.table9` | PS3 nebo BS3 a Figure 1C decision path |
| `rule.pvs1_pm5` | PVS1 a PM5 PTC; PVS1 RNA z přesného Table 4 rozhodnutí, schváleného ERepo registru, jednoznačné ST2 větve nebo jako nebodované podklady pro odbornou revizi |
| `rule.clinical_lr` | PP4 nebo BP5 z validované kombinované klinické LR evidence |
| `rule.protein_ps1` | Proteinové PS1 ze schváleného registru referencí |
| `rule.bioinformatic.figure1a` | PP3, BP4, BP7 a BP1 podle Figure 1A |
| `policy.evidence_interactions` | Mechanism-aware zachování nebo potlačení překrývající se evidence |
| `policy.enigma_combination` | BA1 stand-alone, ENIGMA Table 3 nebo bodová metoda pro mixed evidence |
| `review.manual_triage` | RNA, splice PS1, protein PS1 a initiation review výstupy |
| `contract.variant_assertion` | Kontrola úplnosti a vnitřní konzistence výsledku |
| `projection.public_result` | Převod typovaného výsledku do veřejného API kontraktu |

Verzované klasifikační endpointy `/api/v1/classify` a
`/api/v1/classify/batch` vyžadují individuální klíč v hlavičce
`X-ARIANE-API-Key`. Server uchovává pouze SHA-256 otisk klíče v chráněném
registru mimo Git. Při chybějícím nebo neplatném klíči vrací HTTP 401. Pokud
registr chybí nebo je poškozený, API selže uzavřeně s HTTP 503. ID klíče se
použije jako technická identita ve statistikách, tajná hodnota se neloguje.
Každý klíč má na reverse proxy limit 30 HTTP požadavků za minutu s krátkým
burst limitem 3. Jeden klíč proto nemůže neomezeně násobit paralelní batch
požadavky.

Backend před zahájením klasifikace atomicky rezervuje denní kvótu pro ID
ověřeného klíče. Výchozí limit je 5 000 variant za UTC den a lze jej změnit přes
`ARIANE_API_DAILY_CLASSIFICATION_LIMIT`. Jednotkou je varianta, nikoli HTTP
požadavek. Batch o deseti variantách proto spotřebuje deset jednotek. Do kvóty
se započítá i pokus, který následně skončí chybou zdroje. Neplatná položka, která
neprojde vstupní validací, jednotku nespotřebuje a zůstává omezená HTTP rate
limitem. Jde o omezení provedené práce, ne o statistiku úspěšných výsledků.
Rezervace používá samostatnou tabulku
v perzistentní databázi usage events a probíhá v transakci `BEGIN IMMEDIATE`.
Souběžné požadavky proto nemohou překročit limit kontrolou stejné staré hodnoty.
Při nedostupném úložišti programové klasifikační API selže uzavřeně s HTTP 503.
Vyčerpaný limit vrací HTTP 429, čas resetu a počet zbývajících jednotek.

Reverse proxy současně povoluje nejvýše čtyři probíhající klasifikační požadavky
z jedné IP adresy a dva pro jeden API klíč. Statické soubory, health endpoint a
ostatní lehké routy se do tohoto limitu nepočítají. Samostatný limit podle
krátkodobé UI session se nepoužívá. Novou anonymní session lze získat načtením
hlavní stránky, takže by takový limit nebyl spolehlivou ochranou. UI chrání
limit podle IP adresy a limit souběžných klasifikací.

Endpoint `/api/v1/capabilities` zůstává veřejný a zveřejňuje pouze požadovaný
způsob autentizace. Staré endpointy `/api/classify` a `/api/classify/batch`
vyžadují stejný API klíč jako verze v1. Webové rozhraní používá oddělené cesty
`/ui-api`. Při načtení hlavní stránky server vytvoří krátkodobou podepsanou
relaci v HttpOnly cookie. API klíč proto není vložen do HTML ani JavaScriptu.
Zápisové požadavky navíc musí mít hlavičku Origin odpovídající ARIANE serveru.
Relace dokládá načtení stejného webového rozhraní, není uživatelským přihlášením.
Reverse proxy proto nadále omezuje interaktivní klasifikaci na 30 požadavků za
minutu pro jednu IP adresu s krátkým burst limitem 3. Batch ve webovém rozhraní
používá jednu souběžnou klasifikaci a mezi zahájením požadavků zachovává alespoň
2,1 sekundy. Produkční podpisový klíč `ARIANE_UI_SESSION_SECRET` je uložen mimo
Git v `/etc/ariane/ariane.env`.
Instalační a restartovací skripty existující hodnotu nemění. Její vědomá rotace
zneplatní dříve vydané cookies a uživatel musí znovu načíst hlavní stránku.
Hlavní HTML odpověď se neposílá z cache. Všechny lokální CSS, JavaScript a ikona
používají v URL `ARIANE_VERSION` doplněnou otiskem skutečného obsahu souborů.
Změna frontendového souboru proto vynutí novou URL i tehdy, kdyby při vývoji
nebyla zvýšena verze aplikace. Prohlížeč po nasazení nemůže spojit nový backend
se starým cachovaným klasifikačním modulem.

Frontend používá Alpine.js 3.17.2 z přesně verzované URL. Atribut `integrity`
obsahuje SHA-384 otisk distribuovaného souboru a `crossorigin="anonymous"`
umožňuje prohlížeči integritu ověřit. Plovoucí verze `3.x.x` se nepoužívá.
FastAPI přidává na všechny odpovědi `Content-Security-Policy`,
`X-Frame-Options: DENY`, `X-Content-Type-Options: nosniff`, `Referrer-Policy`
a omezení `Permissions-Policy`. Ochrana proto platí i při přímém spuštění přes
Uvicorn, nejen za produkčním nginxem.

Použitý standardní Alpine build vyhodnocuje deklarativní výrazy v atributech
a vyžaduje `unsafe-eval` v `script-src`. CSP přesto omezuje skripty na vlastní
origin a přesně kontrolovaný jsDelivr soubor, zakazuje objekty a vložení stránky
do rámce. Odstranění `unsafe-eval` vyžaduje přechod na Alpine CSP build a převod
složitých výrazů z HTML do pojmenovaných metod. Dokud tento převod není hotový,
nesmí být `unsafe-eval` z hlavičky odstraněno, protože by se rozhraní nespustilo.

Zdrojová šablona není jeden soubor. `frontend/index.html` obsahuje pouze shell
a explicitní značky pro části `search`, `classification-result`, `manual-review`,
`external-comparison`, `rules-explorer` a `batch`. Manuální revize se dále skládá
z částí pro klinickou evidenci, funkční evidenci, RNA a splice evidenci,
proteinové PS1 a amended výsledek. Backend je při startu složí funkcí
`backend/presentation/frontend.py::load_frontend_template`.

CSS je rozděleno podle odpovědnosti. Navigace, batch, rozhodovací cesty,
prohlížeč pravidel, manuální revize a zdrojové karty mají samostatné soubory.
Rozdělení nemění DOM ani pořadí pravidel. Regresní testy pracují se složenou
šablonou a asset version zahrnuje všechny soubory ve `frontend/static`.

Frontend zůstává bez build kroku. Jednotlivé Alpine stavové a metodové objekty
skládá `frontend/static/js/composition.js`. Kompozice při duplicitním klíči
selže s uvedením obou modulů; později načtený modul proto nemůže tiše přepsat
stav nebo metodu jiného modulu. Spustitelné JavaScriptové testy ověřují
kompozici, načtení klasifikace, bezpečné předvyplnění manuální revize a
odeslání amended výsledku s mockovaným transportem.

### 15.2 Graf pro ručně doplněnou evidenci

Přepočet po ručně doplněné odborné evidenci používá samostatný graf
`ariane.vcep.manual-evidence`, verze `3.0.0-single-rule-owner`.

| Uzel | Úloha |
| --- | --- |
| `contract.manual_evidence_inputs` | Kontrola struktury automatických a ručních kritérií |
| `rule.manual_evidence` | Jediný vlastník kontroly podkladů, síly, interakcí a review-adjusted ENIGMA klasifikace |

Frontend ruční evidence neobsahuje kopii prahů ani funkci pro odvození síly.
Odesílá původní automatická kritéria, kontext varianty a surová pole formuláře
do backendového grafu. Způsobilost kritéria, úplnost podkladů, sílu, body a
interakce evidence vrací výhradně backend. Také úplnost formuláře, tedy výběr
kritéria, jméno hodnotitele, datum, poznámku a zdroj, kontroluje backendový API
model. Klient pouze odesílá surová pole a zobrazuje odpověď.
Auditní export přebírá odvozené síly z backendového `amended_working_result` a
nevytváří vlastní výpočet.

Implementace ruční evidence není soustředěna v jednom souboru.
`backend/review/definitions.py` vlastní obsah formulářů a odkazy,
`strength.py` odvozuje sílu ze strukturovaných údajů, `validation.py` vrací stav
úplnosti a `service.py` sestavuje amended working classification. Soubor
`manual_evidence.py` je pouze kompatibilní veřejná importní fasáda bez vlastní
rozhodovací logiky.

Pokud automatický výsledek obsahuje BA1, zůstává v manuálním grafu
stand-alone benigní klasifikací. Ručně doplněná kritéria se zachovají v
auditní stopě, ale BA1 nepřepínají do bodové klasifikace mixed evidence.

Neúplný odborný podklad vrací validační chybu 422. Neočekávaná interní chyba
uzlu vrací 503. V obou případech se nová klasifikace nevydá a audit obsahuje
identifikátor chybného uzlu. Chybějící podklad se nenahrazuje odhadem, nulou,
fixture hodnotou ani fallbackem.

#### Automatické kontroly kódu

Workflow `.github/workflows/quality.yml` se spouští při každém pushi a pull
requestu. Používá Python 3.12, přesně připnuté GitHub Actions a závislosti z
`requirements-dev.txt`. Povinně spouští Ruff, mypy a úplnou offline sadu pytest.
Konfigurace všech tří nástrojů je v `pyproject.toml`. Ruff kontroluje chyby
syntaxe, neplatné a duplicitní importy a nedefinovaná jména v celém repozitáři.
Mypy je zapnutý přísně pro stabilní doménové, klasifikační policy a frontendové
kompoziční rozhraní; jeho rozsah se může rozšiřovat po typování dalších vrstev.

### 15.3 Hranice získávání dat

Souřadnice, Table 9, gnomAD, SpliceAI, BayesDel, klinické LR, PS1, důležitá
rezidua a exonové CNV získávají samostatné provider uzly uvnitř produkčního
DAGu. Každý provider vrací hodnotu, stav dostupnosti a provenance. Teprve uzel
`contract.evidence_bundle` sestaví typovanou evidenci pro pravidlové uzly.

Síťové API, lokální cache a předpočítané datasety zůstávají zdroji providerů,
nikoli součástí pravidlových uzlů. Nedostupnost se nesmí převést na nulové
skóre, nesplněné kritérium, první nalezené ID nebo náhradní fixture.

PM2 `NOT_APPLICABLE` se určuje explicitní větví genové VCEP policy podle typu
varianty a c. alely. Formulace vysvětlujícího textu `reason` nemůže změnit stav
kritéria. Důvod již uvedený u PM2 N/A se neopakuje v uživatelských warnings.

Konkrétní produkční implementace providerů jsou propojené pouze v
`backend/classification_dag/provider_wiring.py`. `ClassificationInputs` je
doménový typ v `backend/domain/classification.py`, takže provider a runtime
vrstva mezi sebou netvoří importní cyklus. Projektové importy `backend.*` se
nesmějí provádět uvnitř funkcí ani metod. Tento invariant kontroluje AST test
`tests/test_backend_import_architecture.py`. Pravidlové uzly proto mají své
závislosti viditelné na úrovni modulů a načítají pouze předanou typovanou
evidenci.

Stejný test sestavuje graf importů mezi backendovými balíčky a vyžaduje, aby byl
acyklický. Registr runtime cache v `backend/infrastructure/cache_registry.py`
neimportuje jejich vlastníky. Jednotlivé cache při načtení svého modulu registrují
pojmenovanou funkci pro vyčištění; samostatný regresní test kontroluje úplnost
registrace. Tím `infrastructure` nezávisí na `lookups` ani na
`classification_runtime`.

Validace kurátorovaného proteinového PS1 registru patří do
`backend/reference_data/ps1_registry_validation.py`. Kritérium PS1 tuto validaci
používá při načtení registru, ale referenční datová vrstva neimportuje pravidlový
modul. Obecná analýza tvaru a velikosti indelu je ve sdílené doménové vrstvě;
adaptér populačních frekvencí pouze doplňuje schválený transkript. Tyto hranice
odstraňují i nepřímý cyklus mezi `reference_data`, `population_frequency` a
`lookups`, aniž by měnily rozhodovací pravidla.

### 15.4 Inicializace dat a stav připravenosti

Import zdrojových modulů neotevírá referenční soubory ani nevytváří adresáře
pro runtime cache. Načtení a kontrola dat aplikace probíhají v jednom explicitním kroku
`backend/startup.py::initialize_application_data`, který ukládá výsledek každé
kontroly do `StartupStatus`.

Chyba povinného klasifikačního podkladu nezpůsobí nečitelnou chybu při importu
aplikace. Server zpřístupní `/api/health` s HTTP 503, stavem `not_ready` a názvem
konkrétní neúspěšné kontroly. Klasifikační endpointy ve stejném stavu vrátí 503
s kódem `application_not_ready` a žádnou klasifikaci nevydají. Tím zůstává
zachováno fail-closed chování.

Obnovitelné runtime cache a informační podklady jsou vedeny odděleně. Jejich
výpadek se zobrazí jako `degraded` a v `data_issues`; příslušný provider pak
vrátí nedostupnou evidenci podle svého kontraktu. Importní regresní test ověřuje,
že Table 4, Table 9, ERepo RNA, SpliceAI profil, founder registr a lookup moduly
neprovádějí souborové I/O během importu.

### 15.5 Jediná klasifikační implementace

ARIANE neobsahuje starý sekvenční klasifikátor, kompatibilní re-export ani
alternativní runtime režim. Produkce i testy používají veřejný DAG kontrakt.
Testovací adaptér pouze sestaví `ClassificationInputs` a spustí DAG. Neobsahuje
prahy, kombinace kritérií ani jinou klinickou logiku.

### 15.6 Regresní ověření DAG

Regresní testy používají explicitně schválené očekávané třídy, body, kritéria a
review stavy. Pokrývají tutorialové varianty, hlavní typy variant, PVS1 a PM5,
Table 9, proteinové PS1, exonové CNV, klinické LR, BA1 terminální větev, BS1
mixed evidence, PM2 a manuální RNA interakce. Výsledek se neporovnává s druhou
implementací klasifikátoru. Změna klinického výstupu proto vyžaduje vědomou
úpravu schváleného regresního očekávání.

Závěrečná regresní sada je rozdělena podle účelu:

| Oblast | Regresní kontrakt |
|---|---|
| Tutorialové varianty | `tests/test_dag_regression_corpus.py` kontroluje očekávaná kritéria, síly, body, třídu, mixed evidence a N/A větve jednotlivých variant. |
| Nekvantifikovaná RNA | Parametrizovaný test načte všechny záznamy ST2 v kategorii nekvantifikované pacientské RNA. Jednoznačné delece celého exonu s propojeným ST3 zdrojem a použitelnou Table 4 větví musí získat sílu podle Appendix E. Komplexní nebo částečné výsledky musí zůstat bez bodů ve stavu `review_required`. `BRCA1 c.4185G>A` ověřuje PVS1 RNA Strong a nepoužití PP3. |
| Allele-specific RNA | Parametrizované testy oddělují 22 záznamů s explicitním `to confirm not leaky` od 22 záznamů bez tohoto potvrzení. V první kategorii získá šest jednoznačných delecí celého exonu plnou Table 4 sílu a 16 komplexních nebo částečných výsledků zůstane ve stavu `review_required`. Všech 22 záznamů druhé kategorie zůstává bez bodů k revizi, protože samotné allele-specific označení nevylučuje leaky splicing. Kohortní regrese ověřuje `BRCA1 c.4484G>T` jako Likely Pathogenic a `BRCA2 c.9501+3A>T` jako Benign, v obou případech s předvyplněnou RNA revizí. |
| Přesná Table 4 RNA rozhodnutí | Parametrizovaný test načte všech 144 alelových pravidel označených `(RNA)`, ověří jejich kód, sílu, body, verzi a checksum. Dvě N/A alely nesmí získat body. End-to-end testy `BRCA2 c.476-2A>G`, `BRCA2 c.9118-2A>G` a `BRCA1 c.594-2A>C` ověřují také nepoužití SpliceAI a Figure 1A. |
| Founder varianty | Test načte všechny varianty z aktuálního připnutého founder registru a každou nechá projít plným DAGem s frekvencí nad prahy BA1/BS1. U každého záznamu požaduje, aby se BA1 ani BS1 nepřidělilo a důvod zůstal v auditní stopě. Přidání dalšího záznamu do registru jej automaticky přidá do regrese. |
| Hranice posledního exonu | Pro BRCA1 se testují p.1854 a p.1855, pro BRCA2 p.3309 a p.3310. Neurčitelný stop kodon před kritickou hranicí zastaví automatickou klasifikaci a vyžádá odbornou revizi. Změna začínající za hranicí může bezpečně použít N/A i bez určené polohy stop kodonu. |
| Typy variant | `tests/test_variant_type_regression_matrix.py` a `tests/test_bioinformatic_rule_matrix.py` pokrývají rozpoznání typů, větve Figure 1A a interakce s RNA a funkční evidencí. |
| Chybějící zdroje | Startup test odmítá chybějící Table 4, Table 9, ST7, proteinový PS1 registr, ST2, exonový CNV snapshot nebo manifest a gene policy soubory. Provider testy rozlišují nedostupné SpliceAI, BayesDel a souřadnice. Chybějící hodnota se nesmí převést na nulu, nepřítomnost varianty ani náhradní skóre. |

Klasifikační kód neobsahuje větev podle identity `BRCA1 c.4185G>A`. Obecná
RNA logika vychází z kategorie a struktury záznamu ST2, Table 4 a Appendix E.
Stejný fail-closed postup se regresně ověřuje u všech aktuálních
nekvantifikovaných pacientských RNA záznamů v ST2.

U `BRCA1 c.4185G>A` ST2 obsahuje ENIGMA-kurátorovanou LoF kategorii, deleci
exonu 12 a čtyři propojené ST3 studie. Delece se jednoznačně mapuje na výchozí
PVS1 v Table 4. Appendix E proto dává `PVS1 RNA Strong`. Automatický výsledek
má `PVS1 RNA Strong`, `PM2 Supporting` a `PP4 Strong`, celkem 9 bodů a Class 4
podle Table 3. PP3 se nepoužije, protože přímá RNA evidence nahrazuje predikci
stejného splice mechanismu. Tutorialová Class 5 používá PP4 Very Strong;
současný combined LR dává PP4 Strong. Konečná multifaktoriální Class 5 z ST2 se
nepřenáší jako samostatná evidence.

Prezentační kontrakt rozlišuje proteinovou funkční evidenci z Table 9 od RNA
evidence ze Supplementary Tables 2 a 3. Příznak PVS1 RNA proto nesmí vyvolat
hlášku o dostupné Table 9 evidenci. Hláška Table 9 se zobrazí pouze tehdy, pokud
je aplikováno PS3 nebo BS3 s odpovídající auditní stopou Table 9.

Prezentační vrstva používá explicitní ERepo reconciliation pravidlo. Přesná
assertion z checksumovaného snapshotu se rozdělí na `current_agreement`,
`current_discordance`, `historical_context`, `unversioned_context` nebo
`not_found`. Pouze rozdíl proti přesné aktuální v1.2 assertion se označí jako
aktuální diskordance a vyžaduje odbornou revizi. Rozhraní zobrazí obě třídy,
rozsah rozdílu, verzi assertion, datum, kritéria zaznamenaná v ERepo a odkaz na
přesný záznam. Pravidlo nikdy nepřepíše vypočtenou třídu ani nepřidá body.

Pokud se automatický výsledek liší od ENIGMA expert-panel klasifikace, rozhraní
zobrazí rozdíl přímo pod klasifikační kartou. Historická assertion zůstává
oddělena od aktuálního v1.2 výpočtu a nemění kritéria ani body. U
`BRCA1 c.4185G>A` se proto zobrazí historická ENIGMA klasifikace Pathogenic vedle
aktuálního automatického výsledku Likely Pathogenic. Metodická otázka je vedena
v [`open_methodological_and_data_tasks.md`](open_methodological_and_data_tasks.md).

Podrobný návrh a invarianty jsou v
`docs/classification_dag_architecture.md`.

### 15.7 Veřejný přístup k pravidlům a tabulkám

ARIANE používá verzovaný katalog `backend/data/enigma_rule_catalog.json` jako
společný registr pravidel, oficiálních zdrojů a jejich checksumů. Souřadnice
uzlů a spojnic dalších diagramů jsou odděleny v
`backend/data/enigma_rule_diagrams.json`. Prezentační geometrie je tím oddělena
od klasifikační logiky a lze ji upravit bez změny výpočtu kritérií.

Diagramy mají povinnou provenienci:

- `official_redraw` označuje přístupné SVG překreslení konkrétní ENIGMA Figure;
  záznam vždy odkazuje na původní obrazový panel a oficiální dokument;
- `ariane_derived` označuje rozhodovací cestu sestavenou ARIANE z uvedené
  tabulky, appendixu nebo části specifikace. Nejde o novou ENIGMA Figure a
  rozhraní ji tak nesmí označovat.

Překreslené oficiální podklady pokrývají Figure 1A, 1B a 1C ze Specifications,
Appendix Figures 3 až 6 pro PVS1, exonové a PTC/PM5 mapy z Appendix Figures 1,
2, 7 a 8 a mechanism-aware strom Appendix Figure 9. Diagramy bez samostatné
oficiální předlohy pokrývají populační evidenci, způsobilost proteinové PS1
reference, combined clinical LR pro PP4/BP5 a finální volbu klasifikačního
postupu. Každý je v rozhraní viditelně označen jako odvozený diagram ARIANE.

Specializovaný endpoint Table 9 čte stejný validovaný runtime dataset jako
klasifikátor. Obecný prohlížeč navíc zpřístupňuje všech 42 oficiálních tabulek z
odděleného prezentačního snapshotu.

Stránka `ENIGMA rules` zobrazuje rozhodovací stromy, všechny Specification,
Appendix a Supplementary Tables, původní obrázky a verze zdrojů. U aplikovaných
PVS1 pro PTC, kanonické splice varianty, exonové
delece a duplikace, PVS1 (RNA), PS3, BS3, PP3, BP4, BP7 a BP1 lze
rozbalit skutečnou rozhodovací cestu vytvořenou během výpočtu. Ostatní diagramy
zatím slouží jako referenční zobrazení bez předstírané runtime stopy. API vrací
pouze veřejná pole, stránkuje každou tabulku a nikdy nezveřejňuje
lokální cesty serveru. Endpointy a datový
kontrakt jsou popsány v `docs/classification_dag_architecture.md`.

Rozbalená rozhodovací cesta je v tabulce aplikovaných kritérií umístěna do
samostatného panelu přes plnou šířku tabulky. Lineární cesta používá nejvýše tři
uzly na řádek a pokračuje střídavě na dalším řádku. Panel proto nepotřebuje
vodorovný posuvník a zachovává celý text uzlů i pozorovaných hodnot.

Rozhodovací diagramy se zobrazují jako responzivní SVG bez vodorovného posuvníku.
Oficiální Figure používají ručně zadanou geometrii podle předlohy. Každý uzel
může mít vlastní rozměr a každá spojnice vlastní body a pozici popisku. Použitá
cesta obsahuje hodnoty, které podpořily jednotlivé volby, a je barevně odlišena
od nepoužitých větví, pokud klasifikační modul vrací strukturovaný
`decision_path`. Diagram bez připojené runtime stopy se zobrazuje jako obecná
referenční cesta a nesmí předstírat, že byla pro aktuální variantu použita.

SVG renderer vede spojnice jako tenké pravoúhlé trasy se zaoblenými rohy.
Popisky větví mají vlastní malé pozadí a skutečné hodnoty rozhodnutí jsou v
samostatných víceřádkových anotacích nad uzlem, aby se nepřekrývaly s otázkou v
uzlu. Anotace nesmí text zkracovat. Výška anotace a horní prostor SVG se počítají
z celého textu runtime rozhodnutí.

Samostatná galerie obsahuje původní obrazové panely z checksumem ověřených kopií
ENIGMA Specifications a Appendix v1.2. Appendixová média se reprodukovatelně
extrahují skriptem `scripts/extract_enigma_appendix_figures.py`; skript pouze
přejmenuje embedded média a nijak nemění jejich obsah.

## 16. Kontrola aktuálnosti upstream zdrojů

Kontrola integrity aktivních snapshotů a kontrola aktuálnosti jejich upstream
zdrojů jsou dvě oddělené operace. Startup a `/api/health` kontrolují pouze
lokální produkční kontrakt: přítomnost souborů, schéma, manifesty, checksumy a
vzájemnou kompatibilitu. Neprovádějí síťové dotazy a netvrdí, že je použitý zdroj
nejnovější.

Read-only aktualitu zajišťuje centrální registr
`data/sources/source_watch_registry.json` a příkaz:

```bash
python scripts/check_source_updates.py
```

Registr pokrývá oba oficiální ENIGMA CSpec záznamy GN092 a GN097, úplný ClinGen
ERepo export ENIGMA VCEP assertions, UCSC combined clinical LR a gnomAD
population/coverage zdroje. CSpec kontrola porovnává verzi, stav `Released`,
revizi a datum změny strukturovaného API záznamu. ERepo kontrola ukládá SHA-256
úplného exportu pro audit, ale o potřebě revize rozhoduje fingerprint pouze
ENIGMA BRCA1/2 řádků a verze Summary API; změna jiného VCEP proto nevytvoří
falešný poplach. Clinical-LR kontrola znovu používá
checksumový kontrakt aktuálního BigBed. gnomAD kontrola ověřuje identity
aktivních oficiálních Hail objektů a zjišťuje, zda novější release obsahuje
ekvivalentní small-variant produkt; pouhá existence novějšího adresáře nestačí.

Zdroje bez jednoznačného bezpečného `latest` endpointu jsou v reportu explicitně
uvedeny jako `manual_only`. Jde zejména o SpliceAI model a profil, referenční
transkripty a souřadnice, founder registr, klinicky významná rezidua a exon-CNV
evidenci. Tím je viditelné, že vyžadují kurátorskou kontrolu, aniž by automat
předstíral jejich aktuálnost.

GitHub workflow `.github/workflows/source-watch.yml` běží týdně a lze jej spustit
ručně před každým releasem. Kódy výsledku odlišují stav `current`, nález
vyžadující revizi a technicky neprovedenou kontrolu. Síťová chyba source watch
nemění připravenost produkce; aplikace dále používá poslední schválený lokální
snapshot.

Nález nové upstream verze nebo změněných záznamů není vykazován jako chyba CI.
Workflow vytvoří nebo aktualizuje jedno GitHub issue s konkrétním diffem a
odkazem na kontrolu. Technická chyba kontroly zůstává chybou workflow. Samostatný
ručně spouštěný workflow `Prepare source update` může pro podporovaný zdroj
sestavit kandidátní snapshot a otevřít draft pull request. Kandidát se vytváří
pouze v GitHub runneru a aktivní data ani server nemění. Aktualizace vstoupí do
větve `main` až po odborném schválení a merge pull requestu.

Automatická kandidátní větev je dostupná pro ERepo ENIGMA assertions a UCSC
clinical LR. Clinical-LR kandidát stáhne a archivuje nový BigBed, ověří připnutý
`bigBedToBed`, přestaví odvozený snapshot a připraví diff LR, PP4/BP5 prahových
přechodů a změn směru evidence. CSpec změny dostávají metodický report s verzí,
revizí a datem, nikoli automatickou implementaci pravidel. gnomAD report odlišuje
novější ekvivalentní datový produkt od jiného typu release a změnu identity
aktivního objektu hlásí jako review událost. Rebuild gnomAD zůstává samostatný,
protože vyžaduje Hail, kontrolu coverage a schválený výběr release.

Žádný checker nesmí zapisovat do aktivních dat, měnit manifest ani aktivovat
release. Každá nalezená změna nejprve vytvoří kandidátní podklad. Aktivace
vyžaduje kontrolu release notes a ENIGMA kompatibility, zdrojovou identitu,
record-level a criterion-level diff, kontrolu prahových přechodů, cílené i úplné
regrese a zaznamenané odborné schválení. Přesný provozní postup, význam stavů a
návratových kódů popisuje
[`source_freshness_and_update_policy.md`](source_freshness_and_update_policy.md).
