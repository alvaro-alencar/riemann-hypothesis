# Etapa 16 — Vaughan com coprimalidade e eliminação parcial do Tipo II

10/12/2026. Segunda iteração da mesma rodada, continuação da Etapa 15. As estimativas aritméticas para mu usam RH. Demonstrações em texto, sem nova certificação Lean. Não é prova de Legendre; originalidade perante a literatura não estabelecida.

## 1. Estimativa de Mertens com exclusão de primos

Fixe 0<epsilon<=1/4, delta=eta=epsilon/8, k>=ceil(4/delta), e os cortes inteiros

    U=floor(n^(1-2delta)), V=floor(n^delta), R=floor(n^(1-3delta/2)).

Use X,H,b,W,J da Etapa 15. Seja Q qualquer inteiro positivo com Q<=n^(delta/4), e rho_Q=phi(Q)/Q. Defina mu_Q(r)=mu(r) 1_{(r,Q)=1}. Se u_Q(a)=1 quando todos os fatores primos de a dividem Q (inclusive a=1) e 0 caso contrário, então

    mu_Q=mu*u_Q.

A identidade é exata pelo produto de Euler, ou pela multiplicatividade e verificação nas potências de primos. Sob RH, escrevendo sigma=1/2+eta<1,

    |sum_{r<=y} mu_Q(r)| <= C_eta y^sigma prod_{p|Q}(1-p^-sigma)^(-1).

O produto é n^o(1) uniformemente em Q<=n^(delta/4): seu log é O_sigma(sum_{p|Q} p^-sigma). Separe p<=log n, para os quais a soma sobre todos os inteiros dá O((log n)^(1-sigma)), e p>log n, dos quais há no máximo log Q/loglog n, cada um contribuindo <=(log n)^-sigma. A estimativa de Mertens resultante vale para todo y>=1, com o fator n^o(1) independente de y e Q.

A série de Dirichlet de mu_Q é 1/zeta(s) prod_{p|Q}(1-p^-s)^(-1). Por soma parcial e a estimativa precedente, em s=1,

    sum_{r>=1} mu_Q(r)/r=0,
    sum_{r>=1} mu_Q(r) log r/r=-1/rho_Q.

As caudas a partir de U são O_eta(n^o(1) U^(sigma-1) log(2U)). O sinal da segunda igualdade vem de diferenciar r^-s e usar (1/zeta)'(1)=1. Estas igualdades não dependem de GRH de caracteres não principais; RH ordinária basta para a estimativa de Mertens utilizada.

## 2. Poisson com coprimalidade

Para (d,Q)=1, imponha (m,Q)=1 às somas da Etapa 15. Escreva 1_{(m,Q)=1}=sum_{e|Q,e|m} mu(e) e aplique Poisson a m=e j. O log(e j) corresponde a log((X+Hv)/d) no peso escalado, independente de e.

O modo zero é multiplicado por sum_{e|Q}mu(e)/e=rho_Q. A soma dos erros de Poisson é

    O_k(tau(Q) log(2n)(d Q/H)^(k-1)),

com o log dispensável para a soma sem log. Ao somar d<=D com coeficientes de módulo <=log(2d), o erro é O_k(H log(2n) (D Q/H)^k), pois tau(Q)<=Q. A mesma cota inclui a soma com log quando o coeficiente é mu(d). Estes limites são uniformes, com constantes dependentes de k, e todos os suportes D usados abaixo são <=b.

## 3. Proposição: duas partes do Tipo II são removíveis

Defina I_Q, B_Q como a decomposição de Vaughan ponderada por W(l) 1_{(l,Q)=1}, e

    B_Q^short=sum_{U<r<=R,m>V,(rm,Q)=1} mu(r) alpha_V(m) W(rm),
    B_Q^long =sum_{r>R,m>V,(rm,Q)=1} mu(r) alpha_V(m) W(rm).

Escreva L_{V,Q}=sum_{e<=V,(e,Q)=1} Lambda(e)/e. Expandir alpha_V e agrupar r e=d fornece coeficientes de módulo <=log d, suportados em d<=RV. A restrição m>V não cria erro: alpha_V(m)=0 para m<=V, e a expansão pode percorrer todos os m positivos.

Aplicando §2, obtemos

    I_Q=rho_Q sum_{r<=U} mu_Q(r)/r [J-H log r-H L_{V,Q}]
             +O_k(H log n (UV Q/H)^k),

    B_Q^short=rho_Q sum_{U<r<=R} mu_Q(r)/r [J-H log r-H L_{V,Q}]
             +O_k(H log n (RV Q/H)^k).

Pelo §1, o primeiro modo zero é H+O_eta(H n^o(1) U^(-1/2+eta) log² n), e o segundo é O_eta(H n^o(1) U^(-1/2+eta) log² n). Isso usa J=O(H log n), L_{V,Q}=O(log² n) e rho_Q<=1. Note que o termo principal H independe de Q: o fator rho_Q cancela exatamente o 1/rho_Q da derivada da série de mu_Q.

Como RVQ<=n^(1-delta/4), UVQ<=n^(1-3delta/4), k>=4/delta, e 1+(1-2delta)(-1/2+eta)<=1/2+epsilon/4, segue sob RH, uniformemente nos Q autorizados,

    I_Q=H+O_epsilon(n^(1/2+epsilon)),
    B_Q^short=O_epsilon(n^(1/2+epsilon)).

O log e o fator n^o(1) são absorvidos pela folga no expoente. Essa é uma cota para a soma ASSINADA, não para a soma de módulos. Não se afirma que cada soma interna seja pequena.

Se Q<=n^(delta/4)<X, qualquer l no suporte de W com Lambda(l)>0 e (l,Q)>1 é potência própria de primo (um primo l que divide Q seria <=Q). A estimativa elementar das etapas anteriores dá massa total dessas potências O_k(log n loglog n). Logo S(n)-S_Q(n) tem essa ordem, e

    S(n)=H+B_Q^long+O_epsilon(n^(1/2+epsilon)).

Também B_1^long-B_Q^long=O_epsilon(n^(1/2+epsilon)), por subtração destas identidades. Isso remove a contribuição conjunta dos produtos com algum fator primo de Q, não cada produto.

Em particular, tome Q=prod_{p<=z}p, z=(delta/8)log n. Pela estimativa theta(z)<=2z para z grande (PNT), Q<=n^(delta/4). Então ambos os fatores r,m da soma restante têm todos os fatores primos >z. A eliminação atinge apenas z de ordem log n, não z de ordem n^c. Não se substitui o produto Q por um crivo de nível arbitrário sem estimar seus erros.

**Condição suficiente residual:** para algum c>0 fixo, B_Q^long>=-(1-c)H para todos n suficientemente grandes implica S(n)>=c H+o(n), logo um primo genuíno no intervalo. Não demonstramos essa desigualdade.

## 4. O modo zero de toda a parcela residual também é pequeno

Formalmente expandindo alpha_V e aplicando Poisson para cada r, a contribuição da frequência zero de B_Q^long é

    rho_Q sum_{R<r<=floor((b-1)/(V+1))} mu_Q(r)/r
             [J-H log r-H L_{V,Q}],

pois alpha_V(m)=0 para m<=V e r*m<b. A soma de Poisson para cada r é válida com o mesmo ghat da Etapa 15. A estimativa de caudas de Mertens limita o modo zero por O_epsilon(n^(1/2+epsilon)). Porém para r V Q comparável a H ou maior, o erro absoluto de Poisson não fornece ganho. Os modos não nulos envolvem exp(-2pi i ell X/(r e)) e transformadas na escala ell H/(r e), com coeficientes de mu e de Lambda(e) para e<=V. A soma residual permanece um problema de fases recíprocas com cortes móveis. Esta observação é uma separação exata de frequências, não uma cota dos modos não nulos.

## 5. Por que prefixos de Möbius e médias da outra sequência não bastam

Contramodelo (sequências abstratas, sem multiplicatividade). Para n grande, escolha um número par de inteiros consecutivos m no intervalo [ceil(n/4),floor(n/3)], e para cada m tome r_m como o inteiro mais próximo de (X+H/2)/m. Então |r_m m-(X+H/2)|<=m/2<=n/6. Assim (r_m m-X)/H está em [2/5,3/5] para n grande, onde W tem mínimo positivo dependendo apenas de k. Os r_m são distintos e decrescentes em m: a diferença de dois valores reais antes do arredondamento é (X+H/2)/(m(m+1)), maior que 2 para n grande. Ademais r_m>H, logo r_m tem no máximo um parceiro m em todo o intervalo de produtos (X,b).

Alterne s_m=+1,-1 nas linhas consecutivas. Ponha beta(r_m)=s_m, beta=0 fora; ponha a(m)=1+s_m nas linhas escolhidas e 1 fora. Então beta está em {-1,0,1}, a em {0,1,2}; todas as somas prefixadas de beta e de a-1 têm módulo <=1, porque os sinais alternam também quando as linhas são ordenadas por r. Entretanto

    sum_{r,m} beta(r) a(m) W(rm) = sum_{m:s_m=1} 2 W(r_m m) >>_k n.

A soma usa apenas r>R e m>V para os cortes acima, pois r~n e m~n. Invertendo as escolhas de a nas linhas, obtém-se uma soma negativa de módulo >>_k n. Isto mostra que mesmo informação prefixada O(1) não garante cancelamento o(n) para uma bilinear com a geometria dos quadrados. Pode-se obter um único modelo para infinitas escalas: escolha n_j crescendo tão rapidamente que os r anteriores fiquem abaixo de R_j, os futuros acima de b_j, e todos os blocos de m e de r sejam disjuntos dentro de cada sequência. Cada bloco tem número par de linhas e soma zero das perturbações, logo as discrepâncias permanecem <=1. O mesmo cálculo vale em cada escala.

O modelo usa Q=1; não afirma impossibilidade sob coprimalidade adicional, não representa mu ou alpha_V reais, nem prova independência de RH e Legendre. Serve apenas para impedir a inferência a partir de estimativas unidimensionais de prefixos.

## 6. Testes efetivamente executados nesta rodada

Código: research/esmeralda/vaughan_smooth_test.py. Dependências: Python, NumPy.

    python research/esmeralda/vaughan_smooth_test.py --test
    python research/esmeralda/vaughan_smooth_test.py

Execução local: 5/5 testes aprovados em 0.128 s. O teste da identidade de Vaughan substituiu log p por pesos inteiros de primos e definiu log(n) pela soma de pesos dos divisores; isso verificou a identidade de convolução exatamente, sem tolerância flutuante. Também foram testadas a convolução mu_Q=mu*u_Q, a integral racional do kernel, a decomposição numérica e o modo zero com coprimalidade, e o contramodelo de emparelhamento em aritmética exata.

O crivo foi até 2049², com n=32,64,128,256,512,1024,2048, Q=1 e Q=30. São 14 configurações finitas. Os cortes de demonstração são assintóticos; no relatório usamos deliberadamente cortes ilustrativos U=floor(n^.6), V=floor(n^.2), R=floor(n^.7), k=6 e Q fixo, não os parâmetros conservadores do teorema. Q=30 não satisfaz necessariamente o limite assintótico escolhido para os n pequenos. Não usar os números como validação da cota O_epsilon.

| n | Q | I_Q/H | modo zero I_Q/H | B_Q^short/H | modo zero curto/H | B_Q^long/H | S_Q/H |
|---:|---:|---:|---:|---:|---:|---:|---:|
|128|1|1.01462131|1.01462185|0.00546575|0.00544647|-0.16690400|0.85318306|
|128|30|1.78228276|1.86217359|-0.29285014|-0.22957027|-0.63624956|0.85318306|
|512|1|1.02055337|1.02055290|-0.11363399|-0.11362857|0.11337998|1.02029936|
|512|30|1.77898290|1.80270034|-0.30822824|-0.28590491|-0.45045529|1.02029936|
|2048|1|1.30483135|1.30483133|-0.36197800|-0.36197861|0.04013184|0.98298519|
|2048|30|1.63434294|1.62926890|-0.28889923|-0.29431395|-0.36245852|0.98298519|

O relatório integral está disponível pela execução do script. S_Q é massa ponderada de von Mangoldt, não contagem de primos. A precisão flutuante não é certificada. Hash Git local do código efetivamente executado: 58e0e5b3fa7da7a29832a66e057ffbd228a2373e.

## 7. Decisão de pesquisa

Há ganho de potência demonstrado para Tipo I e para a faixa curta de Tipo II, sob RH, inclusive com exclusão conjunta de primos pequenos. O resíduo longo continua sem a cota inferior necessária. Não chamar a identidade de prova ou alegar originalidade.

Para a próxima rodada, priorizar propriedades de mu que não são preservadas pelo contramodelo: extração de fatores primos e somas em fases recíprocas, com os pesos e a escala da seção 4. Comparar com o método de Heath-Brown e as estimativas de Matomäki–Teräväinen; não assumir que suas hipóteses de comprimento cobrem a nossa faixa crítica. Exigir ganho real de escala ou interromper a direção. A auditoria formal de RH permanece separada.

Nenhum PR upstream, merge, alteração de main, execução remota ou gasto externo iniciado nesta etapa. Formalização Lean e validação da originalidade continuam pendentes.
