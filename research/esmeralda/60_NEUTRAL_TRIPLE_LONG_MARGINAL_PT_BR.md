# Etapa 60 — Reservatório neutro de triplos e marginal do primo longo

11/12/2026. Base 2be59036401d290d568024b7ce442b873a1d9235; HEAD e etapas 56–59 lidos. Resultado incondicional relativamente a RH, para contramodelos agregados; não é uma cota pontual de E_Q. Sem reivindicação de prioridade.

## 1. Restaurar a massa sem perturbar os dois momentos

Use as definições das etapas 58–59: X=N², X<t<4X, n=floor(sqrt(t)), kernel fixo periódico contínuo não negativo w de integral 1, W=w((t-n²)/(2n+1)), A(t)=sum_{d|t,d²<t} lambda(d) log(t/d²), A0(t)=sum_{d|t,d²<t} lambda(d), C=sum W sobre primos, S=sum W log p sobre primos. Seja c=1/4, a=c/2=1/8. Considere somente compostos livres de quadrados com menor primo >n^c nas modificações.

Se t=pqr com p<q<r e r>pq, os divisores abaixo da raiz são 1,p,q,pq; logo A0=1-1-1+1=0 e A=0 por expansão dos logaritmos. O setor é neutro para ambos os momentos, não para a massa. Denote sua contagem ponderada por U_w. Afirmamos

    U_w/C -> U = integral_{a<u<v, u+v<1/2} du dv/[uv(1-u-v)]
      = integral_a^(1/4) log((1-2u)^2/u) du/[u(1-u)].

Para o modo zero, congele p>X^a e as coordenadas u=log p/log X, v=log q/log X. Fora de uma faixa de largura epsilon nas retas u=a, u=v e u+v=1/2, a condição r>pq equivale assintoticamente a u+v<1/2 para r em (X/(pq),4X/(pq)). Nessa região r>q automaticamente. O TNP uniformemente dá #r=(3+o(1))X/[pq(1-u-v)log X]. Somação parcial do TNP dá a medida de reciprocidade du/u e dv/v; a integral segue. Nas faixas de borda, o majorante #r << X/(pq log X), as coordenadas afastadas de zero e a convergência das medidas de reciprocidade dão limsup normalizado O(epsilon). O corte móvel difere do congelado apenas em u=a+O(1/log X). Primeiro X->infinito, depois epsilon->0. Integrando em v de u a 1/2-u resulta a segunda expressão.

Para o modo não zero k fixo, agrupe b=pq, cujo coeficiente beta(b) é indicador pois a fatoração ordenada é única, e a'=r, com alpha(a') indicador de primo. Congele o corte pequeno p>X^a; sua perda foi controlada acima. Faça blocos diádicos em a',b; a'>b e X<a'b<4X garantem a'>>sqrt X, b>>X^(1/4). O lema de segunda derivada da Etapa 58 dá O_k(X^(7/8)) por bloco (Cauchy-Schwarz em a', diagonal 1/V, off-diagonal X^(1/4)/U+X^(-1/4)). As condições de suporte em a' para cada b e para cada par b,b' são intervalos, inclusive a'>b. O(log² X) blocos são desprezíveis ante X/log X. Transferência para W por aproximação trigonométrica uniforme e |v(t)-{sqrt t}|<=1/(4H) como na Etapa 58. Para primos, C~3X/log X por Tolev. Não há uniformidade em kernel ou frequência crescente.

## 2. Contramodelo que conserva os três momentos

A medida de contagem dos semiprimos da Etapa 59 dá B_w/C -> integral_a^(1/2) du/[u(1-u)]=log 7; sua massa logarítmica M2/S -> L2=2 log(7/4)>1. Para triplos equilibrados, 2T_w/C -> L3=2I(a)>1 pelas Etapas 57–58. Ao aplicar o modelo da Etapa 58, zerando primos, elevando semiprimos por 1/L2 e reduzindo triplos equilibrados por 1/L3, o excesso de massa dividido por C tende a

    delta=log(7)/(2 log(7/4))-3/2.

Temos 0<delta<1/4: as duas comparações equivalem respectivamente a 7*4^3>7^3 e 4^7<7^5, verificadas exatamente. Além disso U>=4/15: o retângulo u em [1/8,3/16], v em [3/16,5/16] está no domínio salvo fronteiras; u*v*(1-u-v) cresce em cada coordenada ali (1-2u-v>0 e 1-u-2v>0), e seu máximo é 15/512. A área é 1/128. Logo U>=4/15>delta.

Defina b(t) independente de N e do kernel: 0 nos primos; 1+1/L2 nos semiprimos admissíveis; 1-1/L3 nos triplos equilibrados admissíveis; 1-delta/U nos triplos desequilibrados admissíveis; 1 nos demais. Todos os pesos estão em [0,2]. O peso não modifica inteiros com quadrados próprios. Por neutralidade do novo setor e pelas capacidades anteriores,

    Delta A=o(X), Delta A0=o(X/log X), Delta 1=o(X/log X),

onde Delta F=sum W(b-1)F. Vale para cada kernel fixo, simultaneamente para qualquer família finita, e também com fatores de módulo Q fixo excluídos (todas as modificações têm fatores >n^c). A separação da Etapa 59 para DOIS setores permanece correta; a inclusão do setor neutro restaura a conservação de massa. Não é contramodelo da aritmética real ou de Legendre, nem uma afirmação pontual.

## 3. Uma marginal que detecta a ampliação

Ponha L(t)=1 se P^+(t)>sqrt(t), e 0 caso contrário. Isso é também a contagem de divisores primos longos, pois só pode existir um. Para todo t livre de quadrados com 1<=omega(t)<=3,

    1_{t primo}=A0(t)+2(1-L(t)).

Prova: primo tem A0=1,L=1; semiprimo distinto tem A0=0,L=1; triplo equilibrado tem A0=-2,L=0; triplo desequilibrado tem A0=0,L=1. Portanto, para qualquer janela e pesos W>=0, qualquer perturbação apoiada nesses quatro setores que elimine primos satisfaz exatamente

    -C=Delta A0+2 Delta 1-2 Delta L,
    Delta L=C/2+Delta A0/2+Delta 1.

Se conservar A0 e a massa, altera necessariamente a marginal longa em C/2. Não depende de teto de pesos, da fase nem de hipóteses analíticas. No modelo agregado da seção 2, Delta L=(1/2+o(1))C. A marginal longa pode ser escrita como sum_{r primo} sum_{m<r, X<mr<4X} W(mr)b(mr), e analogamente por janela. Este é um alvo aritmético mais discriminante que o momento de massa.

Para todo livre de quadrados com P^+>sqrt(t), escreva t=rm, r primo >m. Os divisores pequenos são exatamente os divisores de m. Por expansão de produto, A0=0 se m>1 e A=0 se m tem pelo menos dois fatores distintos; para m primo A=2log m, para m=1 A=log t. Isso isola a contribuição física do setor longo: somente primos e semiprimos contribuem a A. Para todos os livres de quadrados, a identidade anterior tem correção J(t)=1_{P^+<sqrt(t)}(A0(t)+2), nula nos triplos equilibrados mas não necessariamente em setores superiores; precisamente 1_primo=A0+2(1-L)-J. Não inferimos que a marginal longa sozinha elimine contramodelos com quatro ou mais fatores. Quadrados próprios permanecem intocados pelo modelo. Não obtemos uma estimativa pontual não trivial da marginal longa.

## 4. Testes executados

Script neutral_triple_marginal_test.js: execução do corpo de run em V8 antes de escrever; SPF até 4.194.304, enumeração de divisores por máscaras, 1920 janelas. Identidades A0 e logaritmos substitutos aditivos inteiros exatos (valores bem abaixo de 2^53); comparação de corte p^4>n exata nessa escala. Para teste de ajuste finito, com C,S,B,M,T,U as massas físicas locais, escolha deslocamentos s=S/M, h=-C/(2T), u=(3C/2-sB)/U. Se os denominadores são positivos, zeram exatamente os três momentos em aritmética real e dão Delta L=C/2; só são admissíveis com teto 2 quando todos os deslocamentos têm módulo <=1. O script checa essas identidades em ponto flutuante para logs reais e kernel suave e em BigInt para kernel uniforme e log substituto. Ajustes fora do teto são checagens algébricas, não contramodelos admissíveis. Casos com denominador zero são pulados. Integral por ponto médio é apenas ilustração, a prova de U>delta é racional. Saída efetiva:

```json
{
  "identities": 1989012,
  "largeChecks": 945249,
  "exactFits": 1924,
  "exactFeasible": 3,
  "realFits": 3848,
  "realFeasible": 17,
  "limit": {
    "U": 0.683027858755762,
    "I": 0.5361000594041476,
    "delta": 0.23861262584666676,
    "bUnbalanced": 0.6506546214947432
  },
  "out": [
    {
      "N": 128,
      "uniform": {
        "semis": 1.5575183110728135,
        "logCapacity": 0.9360898672537157,
        "balanced": 0.6260232658336924,
        "unbalanced": 0.2959931064196467,
        "massGap": 0.16385553947104858,
        "unbalancedShift": -0.5535789040936008
      },
      "smooth": {
        "semis": 1.569685984225335,
        "logCapacity": 0.9431117553874185,
        "balanced": 0.6269778565504605,
        "unbalanced": 0.2930520697326426,
        "massGap": 0.16436901592911202,
        "unbalancedShift": -0.5608867259633049
      },
      "blockUniformFeasible": false,
      "blockSmoothFeasible": false,
      "localUniform": 0,
      "localSmooth": 0
    },
    {
      "N": 256,
      "uniform": {
        "semis": 1.7057965730951512,
        "logCapacity": 0.990221031394188,
        "balanced": 0.7495442945679912,
        "unbalanced": 0.43984688297484503,
        "massGap": 0.22264223745426226,
        "unbalancedShift": -0.5061812327700301
      },
      "smooth": {
        "semis": 1.6898750317637032,
        "logCapacity": 0.9809531939199428,
        "balanced": 0.7549927351394413,
        "unbalanced": 0.44064017166522884,
        "massGap": 0.22268671149422525,
        "unbalancedShift": -0.5053708804003664
      },
      "blockUniformFeasible": false,
      "blockSmoothFeasible": false,
      "localUniform": 2,
      "localSmooth": 5
    },
    {
      "N": 512,
      "uniform": {
        "semis": 1.6506903854299027,
        "logCapacity": 0.9896764131431801,
        "balanced": 0.7480897924608216,
        "unbalanced": 0.36838627700127063,
        "massGap": 0.16790919083073175,
        "unbalancedShift": -0.45579654105886414
      },
      "smooth": {
        "semis": 1.6504165327918487,
        "logCapacity": 0.9888180407363555,
        "balanced": 0.7490369558992367,
        "unbalanced": 0.36596790532237006,
        "massGap": 0.16908011868676298,
        "unbalancedShift": -0.46200805105525694
      },
      "blockUniformFeasible": false,
      "blockSmoothFeasible": false,
      "localUniform": 1,
      "localSmooth": 4
    },
    {
      "N": 1024,
      "uniform": {
        "semis": 1.732051869372949,
        "logCapacity": 1.0222898392661046,
        "balanced": 0.8247398584530811,
        "unbalanced": 0.44735464328119595,
        "massGap": 0.19428649571277967,
        "unbalancedShift": -0.43430083632921196
      },
      "smooth": {
        "semis": 1.7289929849510692,
        "logCapacity": 1.0202119152744913,
        "balanced": 0.826765261418288,
        "unbalanced": 0.44651170195683615,
        "massGap": 0.19473906260531937,
        "unbalancedShift": -0.4361342866309573
      },
      "blockUniformFeasible": false,
      "blockSmoothFeasible": false,
      "localUniform": 0,
      "localSmooth": 5
    }
  ]
}
```

## 5. Fontes, decisão e limites

D. I. Tolev, On the joint distribution of the fractional parts of different prime powers, Russian Math. Surveys 44:6 (1989), 192–193, DOI 10.1070/RM1989V044N06ABEH002296, teorema no texto original https://www.mathnet.ru/links/1e8408f72e7dfa4127bc4f681755c2d4/rm1951_eng.pdf (texto recuperado, tentativa de imagem redirecionou ao portal). Andrew Granville, Sieving intervals and Siegel zeros, Acta Arith. 205 (2022), DOI 10.4064/aa201002-25-6, p.2, https://dms.umontreal.ca/~andrew/PDF/SievingSiegel.pdf (texto e imagem conferidos), contexto da barreira clássica de paridade. O argumento neutro e a marginal não são atribuídos a esses trabalhos. Próxima direção: medir a capacidade de J(t) nos setores com quatro ou mais fatores sob restrições adicionais de cofatores; estudar como estimar L sem já resolver a contagem de primos em intervalos curtos. Não houve cota decisiva de E_Q, revisão independente, avaliação de originalidade ou certificação Lean. Legendre e RH em aberto. Sem merge, PR ou build remoto solicitado.
