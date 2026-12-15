# Etapa 165 — Média sobre distâncias no Tipo II: ampliação do domínio recíproco

15/12/2026. HEAD inicial 070f8d6098f2dee8b9c1520c5347e3ebd959fccd (164), main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas integralmente 162–164. O ganho desta rodada está na média de correlações aritméticas, não em nova reformulação da série positiva 158. Sem RH, sem reivindicação de prioridade, sem revisão independente.

## 1. Enunciado e comparação

Na notação e domínio do lema 164, d*l_i<=n^eps, n²<=T<=(n+1)², 1<=j<=n^s, J subintervalo de [n/(2*d*l2),2*(n+1)/l2], obtemos

    sum_{v in J} lambda(v) e(j*T/(d*l1*l2*v)) = O(n^(1-s+o(1)))

para (eps,s)=(.02,.029), (.03,.028), (.04,.027), (.10,.020). Também sem lambda. O o(1) é uniforme para cada regime fixo. Comparativamente, a etapa 164 dava eps=.02,s=.02; não apenas alteramos parâmetros, pois o termo crítico de pequenas distâncias recebe uma economia adicional n^(-w/8) no Tipo II.

## 2. Prova: média antes da raiz

Preserve a decomposição lambda=mu*1_square e a truncagem a<=n^s da 164. Em caixa X<=v<=2X, Y=X/a² e C=j*T/(d*l1*l2*a²), F0=C/Y. Temos Y>>n^(1-eps-2s), Y<<n, n^(1-eps)<<F0<<n^(1+s), constantes uniformes. Cauda da convolução O(X n^-s+sqrt X). Identidade mu=2 mu_L-mu_L*mu_L*1+mu_H*mu_H*1 com W=floor(n^w), ver 164. Tipo I, por segunda derivada, economia relativa min(1-eps-2s-2w-(1+s)/2,(1-eps)/2). O termo curto desaparece.

Tipo II: caixas M>=D, MD~Y, D>>n^w, M>>n^((1-eps-2s)/2). Cauchy-Schwarz no índice maior remove o coeficiente; os demais coeficientes têm módulo n^o(1) por limite divisor. A diagonal normalizada ao quadrado da cota trivial custa O(n^o(1)/D). Fora da diagonal, l,l'~D, h=|l-l'|>=1, F=|C(1/l-1/l')|/M~F0*h/D. Denote por S(l,l') a soma sem coeficientes no intervalo de correlação, de fase C(1/l-1/l')/x. Pela desigualdade de diferenças com R=floor(n^r)<M, extensão por zero e segunda derivada, como na 164,

    |S(l,l')|²/M² << 1/R + sqrt(F*R/M³) + sqrt(M/F)/sqrt R.

Para clareza, a diferença de fase tem segunda derivada ~F*b/M³ para cada deslocamento 1<=b<R, sobre a interseção dos intervalos. O teste de segunda derivada dá O(sqrt(F*b/M)+sqrt(M³/(F*b))); somar os deslocamentos e dividir por R*M produz a última desigualdade. Intervalos arbitrários mais curtos não alteram essa cota absoluta.

Na 164 substituía-se M/F por O(n^eps), mesmo quando h=1. Em vez disso, há O(D) pares por distância h<=O(D); logo

    (1/D²) sum_{l != l'} sqrt(M/F)
       << sqrt(M/F0) * (1/D) sum_{1<=h<=O(D)} sqrt(D/h)
       << sqrt(M/F0).

A última soma normalizada é limitada por comparação integral de h^-1/2. Além disso M/F0~Y/(D F0)<<n^(eps-w). Para o segundo termo basta F<<F0. Por Cauchy-Schwarz também na média das correlações (ou Jensen para raiz),

    (1/D²) sum_{l != l'} |S(l,l')|/M
       << [1/R + sqrt(F0*R/M³) + sqrt(M/F0)/sqrt R]^(1/2).

Finalmente a raiz de Cauchy-Schwarz exterior fornece economia relativa pelo menos

    min(w/2, r/4,
        (3*(1-eps-2s)/2-(1+s)-r)/8,
        (r+w-eps)/8).

A raiz dupla é essencial; não se deve atribuir ao Tipo II o expoente da própria correlação. O termo r-eps da 164 virou r+w-eps. Os coeficientes divisor e o número de caixas custam apenas n^o(1). Não se assume independência dos índices nem distribuição probabilística das distâncias.

Parâmetros (eps,s,w,r):
- (.02,.029,.14,.12): menor economia I/II .02925.
- (.03,.028,.15,.115): menor economia .0285.
- (.04,.027,.15,.112): menor economia .0275.
- (.10,.020,.16,.105): menor economia .020625.

Todos satisfazem R<M, W²<<Y, e economias >=s. Somar a retidos com sum a^-2 limitada preserva O(n^(1-s+o(1))); cauda quadrática também. Sem lambda, usar segunda derivada diretamente em v, cuja economia relativa min(1-eps-(1+s)/2,(1-eps)/2) supera s. Isso encerra o lema sem RH.

## 3. Transferência e ganho real de suporte

Erdős–Turán sobre os subconjuntos lambda(v)=+/-1 (somas comuns e assinadas) com frequências até n^s fornece erro n^(1-s+o(1)) para a contagem bilateral assinada de 164 §3. Principal lambda(l2) h/(d*l1*l2) sum lambda(v)/v, com h comprimento da janela congelada. A economia logarítmica do principal continua a do TNP clássico e Abel; os menores argumentos ainda são >>n^.9. A nova entrada não exige a hipótese de discrepância da 106. O erro é absoluto, NÃO uma economia relativa uniforme em h/(d*l1*l2).

No orçamento interno de 163, alpha=delta=eta=.0065 implica d*l_i<=n^.026<n^.03, multiplicidade de expansões n^.0195+o(1), erro agregado n^.9915+o(1) e cauda quadrática n^.9935+o(1), além da parcela n^(2/3+o(1)). A etapa 164, com .004, tinha n^.992 e n^.996 respectivamente. Alternativamente alpha=delta=eta=.008, regime eps=.04, produz suporte n^.032, multiplicidade n^.024 e erro n^.997+o(1), cauda n^.992+o(1). O segundo regime amplia suporte mas piora erro agregado; não deve ser apresentado como melhora simultânea. O regime eps=.10 amplia o domínio do lema isolado, NÃO autoriza somar n^.10 padrões nem aumentar em cinco vezes o corte de q. A aplicação à norma 163 é dedução que herda os demais lemas e constantes de crivo; nenhum novo valor efetivo de c0 é reivindicado.

## 4. Evidência executada e fontes

Código gap_averaged_discrepancy_165.js, commit 15e22557fdddbbb376ee788d03aad677c2c104ae, blob 85e5147a6aa78b1fe134772a08c488cf512fda3e. O corpo run foi efetivamente executado duas vezes com resultados idênticos antes de publicar o código; o conteúdo recuperado depois coincide com o texto publicado.

Resultados: 34 verificações de expoentes/orçamentos; 32640 classes de distância com raiz superior inteira exata (BigInt, escala 1024); 5592320 pares ordenados contabilizados por multiplicidade, não enumerados; 10660 razões de fase verificadas para pares pequenos, por desigualdades inteiras. Testadas 255 escalas D=2,...,256. Menores economias I/II em unidades 1/160000: 4680,4560,4400,3300. O teste de média usa a cota superior por arredondamento e verifica a soma ponderada <=4D² em cada escala. Os testes não certificam Cauchy-Schwarz, a segunda derivada ou a estimativa assintótica; não houve Lean.

Fontes consultadas nesta rodada: Green–Tao, Quadratic uniformity of the Möbius function, Ann. Inst. Fourier 58 (2008), p.1876 lema 4.1, imagem conferida, https://www.numdam.org/article/AIF_2008__58_6_1863_0.pdf ; Graham–Kolesnik, Van der Corput's Method of Exponential Sums, p.8 teorema 2.2, imagem conferida, https://beckassets.blob.core.windows.net/product/readingsample/666252/9780521339278_excerpt_001.pdf . Erdős–Turán conforme Green–Tao, proposição A.3 (texto recuperado), e TNP conforme eq.1.1. A média de distâncias acima é dedução interna, não atribuída às referências.

## 5. Limites

Ganho efetivo no lema de discrepância e no suporte simultâneo do crivo pequeno. Não prova nova cota global E_Q/H<2, não controla o setor dos semiprimos grandes, nem melhora R_Q. Sem revisão independente, certificação Lean ou limiar efetivo. Decisão: explorar a margem em contagens agregadas por d com pesos, em vez de tomar o pior erro absoluto para todos os d. Main não foi alvo de escrita; sem force, merge, PR upstream, build remoto solicitado ou despesa externa. Legendre e RH continuam em aberto.
