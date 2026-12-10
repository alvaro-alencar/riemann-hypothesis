# Etapa 09 — Multiplicação graduada, caracteres e núcleo de períodos

10/12/2026. Continuação da Etapa 08 (commit 98505c513deb8d8bbd294b395dd30f8d707d7ee4). Todas as referências upstream fixadas no commit 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Resultados em texto sobre as representações complexas e variantes de períodos; não são uma nova construção integral de theta, certificação Lean ou prova de Legendre. Nenhuma alegação de originalidade das identidades clássicas.

## 1. Identificação dos grupos e do gargalo

Fixe D admissível para x=(n+1)^2 como na Etapa 08. O grau L varia somente nas colunas de altura um nos A=#aPlaces. Na origem X_0, a representação de peso variável é V_L=tensor_{tau em aPlaces} Sym^L(C^k), com as demais componentes triviais. Usamos o modelo de polinômios homogêneos, com ação compatível (ou dual em todas as componentes conforme a convenção). O grupo adelicamente definido e o nível J=D.levelX 0 não variam.

- [Weights.lean:58–89](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/UpperBound/Objects/Weights.lean#L58-L89): variar a altura um não modifica columnsY.
- [Columns.lean:798–805](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/UpperBound/Objects/Columns.lean#L798-L805): SourceForm e FormX dependem dos diagramas.
- [ShortColumns.lean:486–587](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/UpperBound/Size/ShortColumns.lean#L486-L587): cada gerador central z_w tem ordem N_D-1 módulo J, onde N_D=D.N (primo de nível, não o índice n), é central e pertence a chosenLevel.
- [ShortColumns.lean:590–650](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/UpperBound/Size/ShortColumns.lean#L590-L650): as formas ramificadas são o núcleo simultâneo das médias cíclicas.
- [LocalDivisibility.lean:513–520](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/UpperBound/Divisibility/LocalDivisibility.lean#L513-L520): os certificados de colength e gauge são para uma única D e a SourceForm fixada, não para produtos de pesos distintos.

## 2. Multiplicação compatível com ramificação em característica zero

Seja H o grupo gerado pelas classes dos z_w módulo J. Os suportes de z_w em w e seu conjugado são disjuntos para w distintos divisores de piN. A condição de pertencimento a J verifica independentemente a congruência em cada w. Logo H é o produto de grupos cíclicos de ordem r=N_D-1 (r>=3 pelos dados admissíveis). J é normal no grupo K gerado por J e z_w, pois estes são centrais, e K está contido em chosenLevel.

O mesmo argumento de liberdade de nível utilizado em [ShortColumns.lean:743–782](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/UpperBound/Size/ShortColumns.lean#L743-L782) aplica-se a K: para todo g, Gamma interseção g K g^-1 é trivial. Portanto a ação à direita de H em Q=Gamma\G_f/J é livre. De fato, se a classe de g z coincide com a de g, existe gamma em Gamma tal que gamma g z=g j com j em J; logo gamma está em g K g^-1, é a identidade e z pertence a J. A classe de z em H é trivial. O conjunto de órbitas O é finito, pela finitude de classes do grupo unitário definido.

Escolha um representante g_o para cada órbita. Para cada grau L, um valor arbitrário v_o em V_L em cada g_o e um caráter chi de H determinam uma forma algébrica de nível J por extensão usando a equivariância racional e a regra F(g_o z)=chi(z)v_o (convenção de ação à direita). A extensão é inequívoca pela liberdade do nível e da ação. A avaliação é assim um isomorfismo complexo

    S_{L,chi} ~= direct_sum_{o em O} V_L.

As médias cíclicas se anulam exatamente nos caracteres não triviais em cada fator de H. Portanto o subespaço ramificado é a soma direta desses componentes. Esta descrição usa o mesmo argumento de extensão por classes livres das delta forms em [ShortColumns.lean:267–313](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/UpperBound/Size/ShortColumns.lean#L267-L313). Não foi formalizada em Lean.

A multiplicação graduada de fibras, dada por simetrização (produto de Cartan), é equivariante para as ações racionais, logo define produto ponto a ponto de formas do nível fixo:

    S_{L,alpha} tensor S_{Delta,beta} -> S_{L+Delta,alpha beta}.

A multiplicação é sobrejetiva como mapa LINEAR do produto tensorial: em cada órbita, qualquer monômio de grau L+Delta em cada fator pode ser escrito como produto de monômios dos graus L e Delta; escolhem-se formas com suporte na mesma órbita e caracteres determinados. Produtos entre órbitas diferentes são zero. Não se afirma que todo polinômio é um único produto.

Se chi é ramificado, é possível escolher alpha e beta ramificados com alpha beta=chi: em cada fator, escolha alpha diferente de 1 e de chi, e beta=chi/alpha. Como r>=3, há pelo menos uma escolha. Esta é uma forma de preservar ramificação. A multiplicação de formas ramificadas arbitrárias não preserva ramificação em geral: um caráter e seu inverso podem produzir caráter trivial, com produto não nulo no modelo de classes livres.

## 3. Limite de uma única seção multiplicadora

A dimensão de S_{L,chi} é #O vezes binom(L+k-1,k-1)^A. Para uma forma de incremento Delta fixa, o posto da multiplicação não pode exceder a dimensão da origem; a fração da dimensão do destino coberta pelo mapa é no máximo

    r_L = [binom(L+k-1,k-1)/binom(L+Delta+k-1,k-1)]^A
        = prod_{i=1}^{k-1} ((L+i)/(L+Delta+i))^A.

Usando log(1+t)>=t/(1+t) para t>=0,

    log r_L <= -A (k-1) Delta/(L+Delta+k-1).

Para ordens da Etapa 08, L=b z0, Delta=b h, L+Delta=b x, h=n+1/2. Temos Delta/(L+Delta)~1/n, k~x^5 e L+Delta>=k para n grande, pelas escalas de D. Assim r_L <= exp(-c A k/n) para uma constante c>0. Isso inviabiliza justificar uma cobertura quase total do espaço de ORIGEM de grau maior por um único multiplicador. Não prova que a imagem projetada no alvo automórfico seja pequena (o alvo pode ter dimensão muito menor).

## 4. Família completa: identidade de coisometria

Dê a cada Sym^L(C^k) o produto interno herdado do tensor de grau L. Na representação polinomial, a base ortonormal correspondente é e_a=sqrt(multinomial(L;a)) X^a, para |a|=L. Multiplicação m(e_a tensor e_b) = sqrt(multinomial(L;a) multinomial(Delta;b)/multinomial(L+Delta;a+b)) e_{a+b}. A identidade multinomial de Vandermonde mostra que, para cada gamma de grau L+Delta,

    sum_{a+b=gamma} multinomial(L;a) multinomial(Delta;b)
                   / multinomial(L+Delta;gamma) = 1.

As preimagens em índices distintos são ortogonais; logo m m*=I. Equivalentemente, a simetrização é a projeção ortogonal para os tensores totalmente simétricos. Isso se estende por produto tensorial aos A lugares. Dando a S_{L,chi} a norma da soma direta das fibras nos representantes g_o, a multiplicação global também é coisometria: é o produto local nos blocos da mesma órbita e é zero fora deles.

Para uma base ortonormal (e_j) de S_{Delta,beta}, escreva M_j(f)=f e_j. Obtemos

    sum_j M_j M_j* = I_{S_{L+Delta,alpha beta}}.

Este ganho é uma identidade de COMPLETUDE, sem a perda de posto da seção única. O produto interno escolhido é o do modelo de classes e tensores; não afirmamos que seja idêntico às normas de Weyl, Petersson ou aos gauges integrais normalizados no upstream. A identidade não fornece uma comparação entre as normas de operadores de Poincare de dois graus por si só.

## 5. Transporte ao período: uma identidade de correlação, não multiplicatividade

[Equivariant.lean:230–263](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/Lib/Weil/Periods/Equivariant.lean#L230-L263) define a função de origem no grupo de Bessel R=U semidireto H_Levi:

    W_f(u h)=psi_U(u) ell_{L,h}(f).

[inner_poincareAt, PoincareMap.lean:146–170](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/UpperBound/Objects/PoincareMap.lean#L146-L170) caracteriza a projeção pelo período contra y. A função sourceFn tem definição genérica em peso; mantendo o grupo de Bessel, ponto g e alvo de peso comum da Etapa 08, podemos definir variantes complexas de período P_{L,chi} pelo mesmo integral de Riesz. O quociente de Bessel é compacto e as funções são contínuas; isso não demonstra uma seesaw identity graduada para tais mapas.

Escolha, em cada lugar ativo, um covetor unitário e sua potência coerente como funcional de avaliação. Para a multiplicação de tensores, avaliações coerentes são multiplicativas. Assim, para f em S_{L,alpha} e e em S_{Delta,beta},

    W_{f e}(r)=W_f(r) F_e(r),   F_e(r)=ell_{Delta,levi(r)}(e).

Aqui F_e é a função NEUTRA no radical unipotente. Multiplicar duas funções W diretamente produziria psi_U² e não psi_U. A identidade usa a função sem o caráter unipotente no segundo fator. O produto de períodos não é o período do produto: integração linear não preserva multiplicação, mesmo para fatores neutros. Não há identidade desse tipo em [SeesawIdentity.lean:675–679](https://github.com/alvaro-alencar/riemann-hypothesis/blob/0799eb736d828bc0009fa33d0c82c3e8db1fd56b/src/New/UpperBound/Seesaw/SeesawIdentity.lean#L675-L679), que vale para peso de origem fixo.

Escreva y_g(r)=y(r g) para um vetor do alvo comum, na notação da fórmula do período (g é o ponto arquimediano). Para duas formas f,f' e dois vetores y,y' do alvo, a identidade acima fornece, por expansão de soma finita e Fubini no quociente,

    sum_j <y,P_{L+Delta,alpha beta} M_j f>
           conj(<y',P_{L+Delta,alpha beta} M_j f'>)
      = double_integral W_f(r) conj(W_f'(s))
               conj(y_g(r)) y'_g(s) K_Delta(r,s) dmu(r)dmu(s),

    K_Delta(r,s)=sum_j F_{e_j}(r) conj(F_{e_j}(s)).

Trata-se de uma correlação verdadeira de períodos definidos dessa maneira, não uma comparação automática com P_{L,alpha}.

### Forma do núcleo

Nos representantes de órbitas e com as normas tensoriais acima, a avaliação neutra em r só consulta o bloco da órbita o(r) da componente finita de levi(r). O transporte pelos pontos racionais e pelo grupo unitário no infinito fornece covetores unitários u_tau(r), com uma fase de módulo um do caráter beta do grupo central finito. Como os pontos racionais e os pontos arquimedianos do grupo definido são unitários, preservam a norma local escolhida. Fixar a convenção de conjugação troca eventualmente o núcleo pelo conjugado, sem alterar seu módulo. Pela identidade multinomial, para covetores escritos em coordenadas,

    K_Delta(r,s) = 1_{o(r)=o(s)} fase_beta(r,s)
                  prod_{tau em aPlaces} <u_tau(r),u_tau(s)>^Delta.

Se d_tau²=1-|<u_tau(r),u_tau(s)>|², então

    |K_Delta(r,s)| <= 1_{o(r)=o(s)} exp[-(Delta/2) sum_tau d_tau²].

Há localização angular quantitativa genuína neste modelo complexo; não significa localização de primos nem controle do erro dos levantamentos theta. Para um único lugar e Haar de probabilidade na esfera unitária de C^k,

    integral |<u,v>|^(2Delta) dv = Delta! (k-1)!/(Delta+k-1)!
                                 = 1/dim Sym^Delta(C^k).

Prova por distribuição Beta(1,k-1) de |<u,v>|² ou por irreducibilidade e média do projetor coerente. A identidade de média é clássica; ver Friedland e Kemp, Most Boson Quantum States Are Almost Maximally Entangled, Proposition 3.1, https://mathweb.ucsd.edu/~tkemp/FK-Boson-Entanglement.pdf . Referência para produto de Cartan: https://comptes-rendus.academie-sciences.fr/mathematique/item/10.1016/j.crma.2018.06.005/pdf . Não reivindicamos novidade dessas ferramentas.

O núcleo normalizado concentra-se à medida que Delta cresce, mas sua massa média também diminui. Não se pode substituir a medida de Bessel pela medida de esfera sem desintegração e justificativa dos fatores. Não se presume que as fases de beta ou as funções do alvo cancelem. Uma cota de módulo do núcleo não é uma cota inferior de determinante, nem implica ganho de sinal no balanço local.

## 6. Próxima verificação e critério de encerramento

A multiplicação graduada resolve o problema de gerar todos os caracteres ramificados, e a família de multiplicadores fornece um operador de correlação bem definido no modelo complexo. O passo seguinte precisa ser quantitativo e efetivamente ligado aos objetos do upstream: estudar a desintegração do período no Levi, normalizações e dimensões, provar compatibilidade dos funcionais coerentes com os funcionais de seesaw e com o good projection, e investigar se há uma comparação de operadores positivos (ou determinantes) entre os três graus, com controle aritmético de colength e dos gauges.

Em particular, a cota da Etapa 08 D2 C/(m b B) <= (1-eta)J/phi(q) ainda não foi obtida; nenhum ganho na escala requerida foi demonstrado. Se a estimativa do núcleo apenas reproduzir cotas independentes ou se a normalização pela dimensão eliminar todo ganho, registrar essa obstrução. Não há motivo para afirmar progresso rumo a uma prova apenas porque a formulação ganhou mais estrutura.

## 7. Testes reproduzíveis e status

    python research/esmeralda/graded_period_test.py

Execução local nesta etapa (10/12/2026): 7 testes aprovados em 0.006 s, biblioteca padrão Python. Fatoração monomial e coisometria verificadas em aritmética racional; média Beta por integração polinomial exata. Testes de caracteres e núcleos em ponto flutuante. Teste de posto por dimensão combinatória exata. Exemplos independentes de períodos em espaços finitos.

| L | Delta | k | A | log da fração máxima de posto |
|---:|---:|---:|---:|---:|
|1000|50|20|1|-0.918079|
|1000|50|20|4|-3.672315|
|100000|10000|100|1|-9.431211|

Valores ilustrativos, não dados admissíveis reais. Hash Git do código executado: 7376eadea2d900168382d476a8406d676f4258da. Lean e Lake não estão instalados localmente. Nenhum teste dos objetos automórficos reais, nenhum PR upstream, merge ou gasto. Main preservada. Originalidade científica e prova de Legendre pendentes.
